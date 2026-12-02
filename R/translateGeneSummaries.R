translateGeneSummaries <- local({
  cache <- new.env(parent = emptyenv())
  function(summaries) {
    output <- rep(NA_character_, length(summaries))
    has_summary <- !is.na(summaries) & nzchar(trimws(summaries))
    texts <- unique(summaries[has_summary])
    if (!length(texts)) return(output)

    model <- pubmedModel()
    installed <- tryCatch(pubmedOllamaModels(), error = function(e) NULL)
    if (!pubmedLocalModelReady(model, installed)) {
      message("Run setupPubmedModel() in R to translate gene summaries with a local model.")
      return(output)
    }
    tag <- if (grepl(":", model, fixed = TRUE)) model else paste0(model, ":latest")
    entry <- installed[[match(tag, vapply(installed, function(item) item$name, character(1)))]]
    keys <- vapply(texts, function(text) {
      digest::digest(list(tag, entry$digest, text), algo = "sha256")
    }, character(1), USE.NAMES = FALSE)
    translations <- vapply(mget(keys, cache, ifnotfound = list(NA_character_)), identity, character(1))
    pending <- which(is.na(translations))
    if (length(pending)) {
      message("Translating ", length(pending), " gene summaries with the local ", model, " model.")
      batches <- split(pending, (seq_along(pending) - 1L) %/% 4L)
      bar <- if (interactive() && length(batches) > 1L) {
        utils::txtProgressBar(max = length(batches), style = 3, width = 30)
      }
      on.exit(if (!is.null(bar)) close(bar))
      for (i in seq_along(batches)) {
        rows <- batches[[i]]
        translations[rows] <- translateSummaryBatch(texts[rows], model)
        for (row in rows[!is.na(translations[rows])]) {
          assign(keys[row], translations[row], envir = cache)
        }
        if (!is.null(bar)) utils::setTxtProgressBar(bar, i)
      }
      if (!is.null(bar)) {
        close(bar)
        bar <- NULL
      }
      if (anyNA(translations)) message("Some gene summaries could not be translated and are NA.")
    }
    output[has_summary] <- translations[match(summaries[has_summary], texts)]
    output
  }
})

translateSummaryBatch <- function(texts, model) {
  keys <- paste0("gene_", seq_along(texts))
  schema <- list(
    type = "object",
    properties = stats::setNames(rep(list(list(type = "string")), length(keys)), keys),
    required = I(keys),
    additionalProperties = FALSE
  )
  instruction <- paste(
    "用简体中文分别解释每条基因功能摘要。每条一到两句，说明主要功能和原文明确提到的生物过程。",
    "只使用对应摘要中的内容，保留基因符号和限定语。不要推断基因在某一通路或疾病中的作用。",
    "返回 JSON 对象，每个输入键对应一条解释。"
  )
  input <- stats::setNames(as.list(texts), keys)
  payload <- list(
    model = model, stream = FALSE, think = FALSE, format = schema,
    options = list(temperature = 0, num_ctx = 8192, num_predict = 256L * length(texts)),
    messages = list(
      list(role = "system", content = instruction),
      list(role = "user", content = jsonlite::toJSON(input, auto_unbox = TRUE))
    )
  )
  answer <- tryCatch({
    response <- pubmedOllamaRequest("/api/chat", payload, timeout = 180)
    if (response$status_code != 200L) return(rep(NA_character_, length(keys)))
    reply <- jsonlite::fromJSON(rawToChar(response$content), simplifyVector = FALSE)
    jsonlite::fromJSON(reply$message$content, simplifyVector = FALSE)
  }, error = function(e) NULL)
  if (!is.list(answer) || anyDuplicated(names(answer))) return(rep(NA_character_, length(keys)))
  vapply(keys, function(key) {
    text <- answer[[key]]
    if (is.character(text) && length(text) == 1L && !is.na(text) &&
        stringi::stri_detect_regex(text, "\\p{Han}")) trimws(text) else NA_character_
  }, character(1), USE.NAMES = FALSE)
}
