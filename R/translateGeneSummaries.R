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
      source$definition[described] <- paste("\u8FC7\u7A0B\u540D\u79F0", info$term_name[described],
                                             "\n\u539F\u6587", definition,
                                             "\n\u8BF7\u7528\u7B80\u4F53\u4E2D\u6587\u89E3\u91CA\u8FD9\u4E00\u8FC7\u7A0B\u3002")
      context <- annotationText(info, "context")
      contextual <- !described & !is.na(context) & nzchar(context)
      source$definition[contextual] <- paste(
        context[contextual],
        "\n\u8BF7\u7528\u7B80\u4F53\u4E2D\u6587\u6982\u62EC\u8BE5\u57FA\u56E0\u96C6\u5927\u81F4\u4EE3\u8868\u7684\u4E3B\u9898\u3002\u6839\u636E\u540D\u79F0\u548C\u5DF2\u5217\u51FA\u7684\u57FA\u56E0\u4F5C\u6982\u62EC\u3002",
        "\u907F\u514D\u6DFB\u52A0\u672A\u5217\u51FA\u7684\u5177\u4F53\u57FA\u56E0\u3001\u56E0\u679C\u673A\u5236\u6216\u8BE5\u8FC7\u7A0B\u6D3B\u6027\u7684\u5224\u65AD\u3002"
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
          "Keep gene symbols and numbers, for example cyclin dependent kinase 2 is \u7EC6\u80DE\u5468\u671F\u86CB\u767D\u4F9D\u8D56\u6027\u6FC0\u91762.",
          "Return a JSON object with one translated name for each input key.")
  } else if (field == "summary") {
    paste("\u7528\u7B80\u4F53\u4E2D\u6587\u89E3\u91CA\u6BCF\u4E2A\u57FA\u56E0\u7684\u4E3B\u8981\u529F\u80FD\uFF0C\u6700\u591A\u4E24\u53E5\u3002\u8BF4\u660E\u7F16\u7801\u7684\u4EA7\u7269\u53CA\u5176\u4E3B\u8981\u751F\u7269\u4F5C\u7528\u3002",
          "\u7701\u7565\u5916\u663E\u5B50\u6570\u91CF\u3001\u526A\u63A5\u53D8\u4F53\u548C\u75BE\u75C5\u6BD4\u4F8B\u7B49\u7EC6\u8282\u3002\u53EA\u4F7F\u7528\u5BF9\u5E94\u6458\u8981\uFF0C\u4FDD\u7559\u7269\u79CD\u548C\u8BC1\u636E\u9650\u5B9A\u8BED\u3002",
          "\u8FD4\u56DE JSON \u5BF9\u8C61\uFF0C\u6BCF\u4E2A\u8F93\u5165\u952E\u5BF9\u5E94\u4E00\u6761\u89E3\u91CA\u3002")
  } else {
    "Explain the biological process in 1\u20132 short sentences of Simplified Chinese. Use the source only. Write Chinese, not English. Return JSON."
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
