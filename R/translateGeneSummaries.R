explainAnnotations <- local({
  cache <- new.env(parent = emptyenv())
  function(info, fields = c("gene_name", "summary")) {
    for (field in fields) {
      info[[field]] <- annotationText(info, field)
      info[[paste0(field, "_zh")]] <- rep(NA_character_, nrow(info))
    }
    source <- info[fields]
    if (identical(fields, "definition")) {
      described <- !is.na(source$definition) & nzchar(source$definition)
      definition <- source$definition[described]
      narrative <- !startsWith(definition, "KEGG pathway modules:")
      definition[narrative] <- substr(definition[narrative], 1L, 360L)
      source$definition[described] <- paste("过程名称", info$term_name[described],
                                             "\n原文", definition,
                                             "\n请用简体中文解释这一过程。")
      context <- annotationText(info, "context")
      contextual <- !described & !is.na(context) & nzchar(context)
      source$definition[contextual] <- paste(
        context[contextual],
        "\n请用简体中文概括该基因集大致代表的主题。根据名称和已列出的基因作概括。",
        "避免添加未列出的具体基因、因果机制或该过程活性的判断。"
      )
    }
    input <- unique(data.frame(field = rep(fields, each = nrow(info)),
                               text = unlist(source, use.names = FALSE)))
    input <- input[!is.na(input$text) & nzchar(trimws(input$text)), , drop = FALSE]
    if (!nrow(input)) return(info)

    model <- pubmedModel()
    installed <- tryCatch(pubmedOllamaModels(), error = function(e) NULL)
    if (!pubmedLocalModelReady(model, installed)) {
      message("Run setModel() in R to explain the annotations with a local model.")
      return(info)
    }
    tag <- if (grepl(":", model, fixed = TRUE)) model else paste0(model, ":latest")
    entry <- installed[[match(tag, vapply(installed, function(item) item$name, character(1)))]]
    keys <- vapply(seq_len(nrow(input)), function(i) {
      digest::digest(list(tag, entry$digest, input$field[i], input$text[i]), algo = "sha256")
    }, character(1), USE.NAMES = FALSE)
    translations <- vapply(mget(keys, cache, ifnotfound = list(NA_character_)), identity, character(1))
    pending <- which(is.na(translations))
    if (length(pending)) {
      message("Explaining ", length(pending), " annotation fields with the local ", model, " model.")
      by_field <- split(pending, input$field[pending])
      batches <- do.call(c, lapply(by_field, function(rows) {
        size <- if (input$field[rows[1L]] == "definition") 1L else 2L
        split(rows, (seq_along(rows) - 1L) %/% size)
      }))
      bar <- if (interactive() && length(batches) > 1L) {
        utils::txtProgressBar(max = length(batches), style = 3, width = 30)
      }
      on.exit(if (!is.null(bar)) close(bar))
      for (i in seq_along(batches)) {
        rows <- batches[[i]]
        translations[rows] <- translateGeneAnnotationBatch(input$text[rows], input$field[rows[1L]], model)
        for (row in rows[!is.na(translations[rows])]) {
          assign(keys[row], translations[row], envir = cache)
        }
        if (!is.null(bar)) utils::setTxtProgressBar(bar, i)
      }
      if (!is.null(bar)) {
        close(bar)
        bar <- NULL
      }
      if (anyNA(translations)) message("Some explanations are unavailable and are shown as NA.")
    }
    for (field in fields) {
      same_field <- input$field == field
      info[[paste0(field, "_zh")]] <- translations[same_field][match(source[[field]], input$text[same_field])]
    }
    attr(info, "explanation_model") <- list(name = tag, digest = entry$digest)
    info
  }
})

annotationText <- function(info, field) {
  if (!field %in% names(info)) return(rep(NA_character_, nrow(info)))
  as.character(info[[field]])
}

translateGeneAnnotationBatch <- function(text, field, model) {
  keys <- if (field == "definition") "explanation" else paste0("gene_", seq_along(text))
  schema <- list(
    type = "object",
    properties = stats::setNames(rep(list(list(type = "string")), length(keys)), keys),
    required = I(keys),
    additionalProperties = FALSE
  )
  instruction <- if (field == "gene_name") {
    paste("Translate each descriptive gene name into Simplified Chinese.",
          "Keep gene symbols and numbers, for example cyclin dependent kinase 2 is 细胞周期蛋白依赖性激酶2.",
          "Return a JSON object with one translated name for each input key.")
  } else if (field == "summary") {
    paste("用简体中文解释每个基因的主要功能，最多两句。说明编码的产物及其主要生物作用。",
          "省略外显子数量、剪接变体和疾病比例等细节。只使用对应摘要，保留物种和证据限定语。",
          "返回 JSON 对象，每个输入键对应一条解释。")
  } else {
    "Explain the biological process in 1–2 short sentences of Simplified Chinese. Use the source only. Write Chinese, not English. Return JSON."
  }
  annotations <- stats::setNames(as.list(text), keys)
  input <- if (field == "definition") text[[1L]] else jsonlite::toJSON(annotations, auto_unbox = TRUE)
  payload <- list(
    model = model, stream = FALSE, think = FALSE, format = schema,
    options = list(temperature = 0, num_ctx = 8192,
                   num_predict = if (field == "definition") 280L else 512L),
    messages = list(
      list(role = "system", content = instruction),
      list(role = "user", content = input)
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
    if (!is.character(text) || length(text) != 1L || is.na(text) ||
        !stringi::stri_detect_regex(text, "\\p{Han}")) return(NA_character_)
    text <- trimws(text)
    if (field != "gene_name") {
      sentences <- stringi::stri_split_boundaries(text, type = "sentence", locale = "zh")[[1L]]
      text <- trimws(paste(utils::head(sentences, 2L), collapse = ""))
    }
    text
  }, character(1), USE.NAMES = FALSE)
}
