pubmedQuestionPlan <- function(question, previous) {
  if (!is.character(question) || length(question) != 1L || is.na(question) ||
      !nzchar(trimws(question)) || nchar(question) > 2000L) {
    stop("'question' must be one nonempty question of up to 2,000 characters.", call. = FALSE)
  }
  if (!is.null(previous)) previous <- pubmedValidatePlan(previous)
  model <- getOption("genekitr.pubmed_model", "qwen2.5:1.5b")
  if (!is.character(model) || length(model) != 1L || is.na(model) ||
      !grepl("^[[:alnum:]_.:-]+$", model)) {
    stop("Set 'genekitr.pubmed_model' to a local Ollama model name.", call. = FALSE)
  }
  answer <- pubmedOllamaPlan(trimws(question), previous, model)
  plan <- pubmedValidatePlan(answer)
  if (!nzchar(plan$gene) && !is.null(previous)) plan$gene <- previous$gene
  if (!nzchar(plan$gene)) {
    stop("Include one gene symbol in your question, such as Spp1 or TP53.", call. = FALSE)
  }
  if (!is.null(previous) && identical(tolower(previous$gene), tolower(plan$gene))) {
    plan$gene <- previous$gene
  } else {
    words <- strsplit(question, "[^A-Za-z0-9_.-]+", perl = TRUE)[[1L]]
    words <- sub("\\.+$", "", words)
    original <- match(tolower(plan$gene), tolower(words))
    if (is.na(original)) {
      stop("The interpreted gene could not be matched to your question. Include its symbol.",
           call. = FALSE)
    }
    plan$gene <- words[original]
  }
  existing_names <- tolower(c(plan$gene, pubmedGeneAliases(plan$gene)))
  groups <- lapply(plan$concepts, function(group) {
    group[!tolower(group) %in% existing_names]
  })
  plan$concepts <- groups[lengths(groups) > 0L]
  plan$model <- model
  plan
}

pubmedValidatePlan <- function(plan) {
  if (!is.list(plan) || !is.character(plan$gene) || length(plan$gene) != 1L ||
      is.na(plan$gene) || !grepl("^([A-Za-z0-9][A-Za-z0-9_.-]{0,39})?$", plan$gene) ||
      !is.list(plan$concepts) || length(plan$concepts) > 8L ||
      !is.logical(plan$exclude_reviews) || length(plan$exclude_reviews) != 1L ||
      is.na(plan$exclude_reviews)) {
    stop("The literature interpreter returned an invalid search plan.", call. = FALSE)
  }
  clean <- function(values, max_terms) {
    values <- unlist(values, use.names = FALSE)
    if (is.null(values)) return(character())
    if (!is.character(values) || anyNA(values) || length(values) > max_terms ||
        any(nchar(values) > 120L) || any(grepl('[[:cntrl:]"\\\\]', values)) ||
        any(!nzchar(trimws(values)))) {
      stop("The literature interpreter returned invalid search terms.", call. = FALSE)
    }
    unique(trimws(values))
  }
  concepts <- lapply(plan$concepts, clean, max_terms = 6L)
  if (any(lengths(concepts) == 0L)) {
    stop("The literature interpreter returned an empty concept group.", call. = FALSE)
  }
  list(gene = plan$gene, concepts = unname(concepts),
       exclude_reviews = plan$exclude_reviews, notes = clean(plan$notes, max_terms = 8L))
}

pubmedOllamaPlan <- function(question, previous, model) {
  schema <- list(
    type = "object",
    properties = list(
      gene = list(type = "string"),
      concepts = list(type = "array", items = list(type = "array",
                                                  items = list(type = "string"))),
      exclude_reviews = list(type = "boolean"),
      notes = list(type = "array", items = list(type = "string"))
    ),
    required = c("gene", "concepts", "exclude_reviews", "notes"),
    additionalProperties = FALSE
  )
  instructions <- paste(
    "Translate a Chinese or English biomedical literature question into a PubMed search plan.",
    "Return a JSON object matching the schema. Never answer the biology question or invent articles.",
    "gene is the single gene symbol explicitly typed by the user or inherited from the previous plan.",
    "Keep gene spelling. If ambiguous, if more than one gene is requested, or if no gene symbol",
    "can be inherited or taken from the question, set gene to an empty string.",
    "concepts is an array of groups of short English search phrases.",
    "AND between groups, OR within a group. Each group is one distinct requirement.",
    "Translate 小鼠 to mouse, 大鼠 to rat, 脑 to brain, 髓鞘 to myelin, 再髓鞘化 to remyelination.",
    "The gene is only in the gene field. Never repeat the gene in concepts.",
    "Use only concepts explicitly requested. Do not add related topics.",
    "Use myelination for 髓鞘形成 and remyelination only if requested.",
    "Use short English terms. Do not translate the question into notes.",
    "Use separate groups for species, tissue, process, and required experiment or model.",
    "If a question refines a previous plan, preserve its unaffected concepts and replace narrowed ones.",
    "Only set exclude_reviews to true when the user requests primary or original research or excludes reviews.",
    "Use an empty notes list when all requested requirements are expressed.",
    "If a requirement cannot be expressed, write only that requirement in notes.",
    "When the user gives no publication-type requirement, use exclude_reviews false."
  )
  messages <- list(
    list(role = "system", content = instructions),
    list(role = "user", content = "找小鼠脑中 Spp1 与髓鞘的原始研究"),
    list(role = "assistant", content =
      '{"gene":"Spp1","concepts":[["mouse"],["brain"],["myelin"]],"exclude_reviews":true,"notes":[]}'),
    list(role = "user", content = "只看再髓鞘化"),
    list(role = "assistant", content =
      '{"gene":"Spp1","concepts":[["mouse"],["brain"],["remyelination"]],"exclude_reviews":true,"notes":[]}'),
    list(role = "user", content = "Find studies of EGFR in lung cancer"),
    list(role = "assistant", content =
      '{"gene":"EGFR","concepts":[["lung cancer"]],"exclude_reviews":false,"notes":[]}')
  )
  if (!is.null(previous)) {
    previous$concepts <- lapply(previous$concepts, I)
    previous$notes <- I(previous$notes)
    messages <- c(messages, list(
      list(role = "user", content = "Use this as the current search plan."),
      list(role = "assistant", content = jsonlite::toJSON(previous, auto_unbox = TRUE))
    ))
  }
  content <- paste(if (is.null(previous)) "New independent search." else "Refine the current search.",
                   question, sep = "\n")
  payload <- list(
    model = model, stream = FALSE, format = schema, options = list(temperature = 0),
    messages = c(messages, list(list(role = "user", content = content)))
  )
  handle <- curl::new_handle(postfields = jsonlite::toJSON(payload, auto_unbox = TRUE),
                             connecttimeout = 3, timeout = 75)
  curl::handle_setheaders(handle, "Content-Type" = "application/json")
  reply <- tryCatch(curl::curl_fetch_memory("http://127.0.0.1:11434/api/chat", handle = handle),
                    error = function(e) {
    stop("Unable to reach local Ollama. Start 'ollama serve' and load the model.",
         call. = FALSE)
  })
  if (reply$status_code == 404L) {
    stop("Ollama model '", model, "' is missing. Run 'ollama pull ", model, "'.", call. = FALSE)
  }
  if (reply$status_code != 200L) {
    stop("Ollama returned HTTP ", reply$status_code, ".", call. = FALSE)
  }
  content <- jsonlite::fromJSON(rawToChar(reply$content))$message$content
  if (!is.character(content) || length(content) != 1L || !jsonlite::validate(content)) {
    stop("Ollama did not return a JSON search plan.", call. = FALSE)
  }
  jsonlite::fromJSON(content, simplifyVector = FALSE)
}
