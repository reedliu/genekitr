pubmedQuestionPlan <- function(question, previous, progress) {
  if (!is.character(question) || length(question) != 1L || is.na(question) ||
      !nzchar(trimws(question)) || nchar(question) > 2000L) {
    stop("'question' must be one nonempty question of up to 2,000 characters.", call. = FALSE)
  }
  if (!is.null(previous)) previous <- pubmedValidatePlan(previous)
  model <- pubmedModel()
  if (!pubmedLocalModelReady(model)) {
    message("Run setModel() in R, then rerun your question. Use term and add_term for keyword searches.")
    return(NULL)
  }

  if (progress) message("Interpreting your question with the local ", model, " model.")
  prompt <- pubmedQuestionPrompt(trimws(question), previous)
  payload <- list(model = model, stream = FALSE, think = FALSE, format = prompt$schema,
                  options = list(temperature = 0, num_ctx = 4096), messages = prompt$messages)
  response <- pubmedOllamaRequest("/api/chat", payload, timeout = 180)
  if (response$status_code != 200L) {
    stop("Ollama could not interpret the question (HTTP ", response$status_code, ").", call. = FALSE)
  }
  content <- jsonlite::fromJSON(rawToChar(response$content), simplifyVector = FALSE)$message$content
  if (!is.character(content) || length(content) != 1L || is.na(content) || !jsonlite::validate(content)) {
    stop("The local model did not return a valid search plan.", call. = FALSE)
  }
  answer <- jsonlite::fromJSON(content, simplifyVector = FALSE)
  plan <- pubmedValidatePlan(answer, require_gene = FALSE)
  if (!is.null(previous)) {
    replace <- unlist(answer$replace, use.names = FALSE)
    if (length(replace) && (!is.numeric(replace) || anyNA(replace) ||
        any(replace != as.integer(replace)) ||
        any(!replace %in% seq_along(previous$concepts)))) {
      stop("The local model proposed invalid changes to the earlier search.", call. = FALSE)
    }
    retained <- previous$concepts[!seq_along(previous$concepts) %in% replace]
    plan$concepts <- unique(c(retained, plan$concepts))
    plan <- pubmedValidatePlan(plan, require_gene = FALSE)
  }
  review_terms <- paste0("\u539F\u59CB\u7814\u7A76|\u539F\u521B\u7814\u7A76|\u6392\u9664\u7EFC\u8FF0|\u4E0D\u542B\u7EFC\u8FF0|\u4E0D\u8981\u7EFC\u8FF0|",
                         "\\b(?:original|primary) (?:research|studies|articles)\\b|",
                         "\\b(?:exclude|no|without) reviews?\\b")
  plan$exclude_reviews <- grepl(review_terms, question, ignore.case = TRUE, perl = TRUE) ||
    isTRUE(previous$exclude_reviews)
  if (!length(plan$gene)) {
    message("Name the genes in your question. For example, use Spp1, Mbp or Plp1.")
    return(NULL)
  }

  mentioned <- unlist(strsplit(question, "[^A-Za-z0-9_.-]+", perl = TRUE), use.names = FALSE)
  mentioned <- unique(c(sub("\\.+$", "", mentioned), previous$gene))
  original <- match(tolower(plan$gene), tolower(mentioned))
  if (anyNA(original)) {
    message("The model could not verify all gene symbols in the question or earlier search. Try naming them explicitly.")
    return(NULL)
  }

  plan$gene <- mentioned[original[!duplicated(tolower(plan$gene))]]
  plan$model <- model
  plan
}

pubmedValidatePlan <- function(plan, require_gene = TRUE) {
  if (is.list(plan) && (is.character(plan$gene) ||
      (is.list(plan$gene) && all(vapply(plan$gene, is.character, logical(1L)))))) {
    plan$gene <- as.character(unlist(plan$gene, use.names = FALSE))
  }
  if (!is.list(plan) || !is.character(plan$gene) || (require_gene && !length(plan$gene)) ||
      anyNA(plan$gene) || !all(grepl("^[A-Za-z0-9][A-Za-z0-9_.-]{0,39}$", plan$gene)) ||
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

pubmedQuestionPrompt <- function(question, previous) {
  schema <- list(
    type = "object",
    properties = list(
      gene = list(type = "array", items = list(type = "string")),
      concepts = list(type = "array", items = list(type = "array", items = list(type = "string"))),
      exclude_reviews = list(type = "boolean"),
      notes = list(type = "array", items = list(type = "string"))
    ),
    required = c("gene", "concepts", "exclude_reviews", "notes"),
    additionalProperties = FALSE
  )
  instructions <- paste(
    "Build a PubMed search plan from a Chinese or English biomedical question.",
    "Return JSON. Include every explicitly requested gene symbol, with the original spelling.",
    "Never invent gene symbols or add genes from the surrounding conditions.",
    "If no gene is specified and there is no previous plan, return an empty gene list.",
    "Translate requested topics into short English phrases, with AND between groups and OR within one group.",
    "Each species, tissue, phenotype, disease or model belongs in its own group when required.",
    "Use only requested topics. Never copy personal details, identifiers, or the full question into a search term.",
    "Use a disease name if given. If only disease is requested, use disease as a topic.",
    "Set exclude_reviews true for original or primary research or when reviews are excluded.",
    "For a refinement, inherit the previous genes unless the user changes them.",
    "When a requirement cannot be expressed as a search, briefly record it in notes."
  )
  messages <- list(
    list(role = "system", content = instructions),
    list(role = "user", content = "Spp1\u3001Mbp \u548C Plp1 \u5728\u5C0F\u9F20\u9AD3\u9798\u4E2D\u662F\u5426\u548C\u75BE\u75C5\u76F8\u5173"),
    list(role = "assistant", content =
      '{"gene":["Spp1","Mbp","Plp1"],"concepts":[["mouse"],["myelin"],["disease"]],"exclude_reviews":false,"notes":[]}'),
    list(role = "user", content = "Find original CFTR studies in ferret airway organoids"),
    list(role = "assistant", content =
      '{"gene":["CFTR"],"concepts":[["ferret"],["airway"],["organoid"]],"exclude_reviews":true,"notes":[]}')
  )
  if (!is.null(previous)) {
    schema$properties$replace <- list(type = "array", items = list(type = "integer"))
    schema$required <- c(schema$required, "replace")
    messages[[1L]]$content <- paste(instructions,
      "In refinement mode, concepts contains only NEW concept groups, never previous groups.",
      "replace lists the 1-based index of each previous topic that should be removed or replaced.",
      "If a specific disease replaces a broad disease topic, list only the broad disease index."
    )
    example <- paste(
      'Earlier plan: {"gene":["Spp1","Mbp"],"concepts":[["mouse"],["myelin"],["disease"]]}',
      "Refinement: \u53EA\u770B\u591A\u53D1\u6027\u786C\u5316"
    )
    previous$gene <- I(previous$gene)
    previous$concepts <- lapply(previous$concepts, I)
    previous$notes <- I(previous$notes)
    messages <- c(messages[1L], list(
      list(role = "user", content = example),
      list(role = "assistant", content =
        '{"gene":["Spp1","Mbp"],"concepts":[["multiple sclerosis"]],"replace":[3],"exclude_reviews":false,"notes":[]}'),
      list(role = "user", content = paste("Earlier plan:",
        jsonlite::toJSON(previous, auto_unbox = TRUE), "\nRefinement:", question))
    ))
    return(list(schema = schema, messages = messages))
  }
  messages <- c(messages, list(list(role = "user", content = question)))
  list(schema = schema, messages = messages)
}
