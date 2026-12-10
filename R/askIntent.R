# genAsk(): a local model turns a question into an intent; R does the rest.
#
# The model only copies values from the question into a fixed schema. Gene
# grounding, species, catalog matching, prechecks, clarifying questions and
# plan construction are deterministic R code, and every plan goes through
# checkPlan() before it is returned.

askTasks <- c("explore", "dev_expression", "meth_rna", "refine", "clarify", "unsupported")

askIntentSchema <- function() {
  list(type = "object", additionalProperties = FALSE,
       required = c("task", "genes", "organism", "study", "region", "stage", "probe", "sample_type", "change_probe"),
       properties = list(
         task = list(type = "string", enum = askTasks),
         genes = list(type = "array", items = list(type = "string")),
         organism = list(type = "string", enum = c("human", "mouse", "unknown")),
         study = list(type = "string"), region = list(type = "string"), stage = list(type = "string"),
         probe = list(type = "string"), sample_type = list(type = "string"),
         change_probe = list(type = "boolean")))
}

askIntentInstructions <- paste(
  "Convert one Chinese or English request into the JSON schema. Copy values from the request; do not invent them.",
  "Tasks: explore = the user names genes and asks what to do next.",
  "dev_expression = RNA expression across brain regions or developmental ages.",
  "meth_rna = correlation of DNA methylation and RNA in the same tumor samples.",
  "refine = the request changes an earlier plan (shown as 'Earlier plan'), e.g. only one region, sample type or probe.",
  "clarify = a supported task but no gene is named. unsupported = any other task.",
  "genes: copy every gene symbol written in the request exactly as written. Never add genes that are not written.",
  "Cohort codes, probe IDs and atlas names are not genes.",
  "organism: human or mouse only when the request says so (\u4eba, \u4eba\u7c7b, human, \u5c0f\u9f20, mouse), otherwise unknown.",
  "study: copy the cancer or cohort words as written (e.g. \u9ed1\u8272\u7d20\u7624, SKCM). region: copy brain region words.",
  "stage: copy age words such as \u80ce\u513f or adult. probe: copy a cg probe ID if written.",
  "sample_type: copy words such as \u8f6c\u79fb\u7076 or primary tumor. change_probe: true when asked to switch to another probe.",
  "Use empty strings for absent values. Return JSON only.")

# Examples use other genes and contexts than the acceptance cases.
askIntentExamples <- function() {
  e <- function(question, task, genes = character(), organism = "unknown", study = "", region = "", stage = "",
                probe = "", sample_type = "", change_probe = FALSE, context = NULL) {
    list(question = if (is.null(context)) question else paste0(question, "\n", context),
         answer = list(task = task, genes = I(genes), organism = organism, study = study, region = region,
                       stage = stage, probe = probe, sample_type = sample_type, change_probe = change_probe))
  }
  list(
    e("Where is SOX2 expressed in the developing human brain?", "dev_expression", "SOX2", "human"),
    e("\u770b PAX6 \u5728\u4eba\u80ce\u513f\u6d77\u9a6c\u7684\u8868\u8fbe", "dev_expression", "PAX6", "human", region = "\u6d77\u9a6c", stage = "\u80ce\u513f"),
    e("\u5728\u4e73\u817a\u764c\u91cc\u770b ERBB2 \u7684 cg18655689 \u7532\u57fa\u5316\u548c RNA \u662f\u5426\u76f8\u5173", "meth_rna", "ERBB2", study = "\u4e73\u817a\u764c",
      probe = "cg18655689"),
    e("\u6211\u4eec\u6d4b\u5230 FADS1 \u548c FADS2\uff0c\u4e0b\u4e00\u6b65\u80fd\u505a\u4ec0\u4e48", "explore", c("FADS1", "FADS2")),
    e("\u770b\u770b\u5b83\u7684\u8868\u8fbe", "clarify"),
    e("Count nuclei in these microscope images", "unsupported"),
    e("\u53ea\u770b\u4e18\u8111", "refine", region = "\u4e18\u8111",
      context = "Earlier plan: task=dev_expression; genes=PAX6; region=; probe=; sample_type="),
    e("\u6539\u6210\u539f\u53d1\u7076\uff0c\u6362\u4e00\u4e2a\u63a2\u9488", "refine", sample_type = "\u539f\u53d1\u7076", change_probe = TRUE,
      context = "Earlier plan: task=meth_rna; genes=ERBB2; study=BRCA; probe=cg18655689; sample_type=Metastatic"))
}

askModelInfo <- function(model) {
  installed <- tryCatch(pubmedOllamaModels(), error = function(e) NULL)
  tag <- if (grepl(":", model, fixed = TRUE)) model else paste0(model, ":latest")
  hit <- Filter(function(x) identical(x$name, tag), installed)
  list(name = model, digest = if (length(hit)) substr(askOr(hit[[1]]$digest, ""), 1L, 12L) else NA_character_)
}

# Call the local model. Returns NULL with a message when it is unavailable.
askIntent <- function(question, previous = NULL) {
  model <- pubmedModel()
  if (!isTRUE(tryCatch(pubmedLocalModelReady(model), error = function(e) FALSE))) {
    message("The local model is not ready. Run setModel(), or edit an example plan: ",
            "readPlan(system.file(\"extdata\", \"plans\", \"tcf7l2-visual.json\", package = \"genekitr\")).")
    return(NULL)
  }
  messages <- list(list(role = "system", content = askIntentInstructions))
  for (ex in askIntentExamples()) {
    messages <- c(messages, list(list(role = "user", content = ex$question),
                                 list(role = "assistant", content = as.character(jsonlite::toJSON(ex$answer, auto_unbox = TRUE)))))
  }
  context <- if (!is.null(previous)) askPlanContext(previous)
  messages <- c(messages, list(list(role = "user", content = paste(c(question, context), collapse = "\n"))))
  payload <- list(model = model, stream = FALSE, think = FALSE, format = askIntentSchema(),
                  options = list(temperature = 0, seed = 42, num_ctx = 4096), messages = messages)
  response <- pubmedOllamaRequest("/api/chat", payload, timeout = 180)
  if (response$status_code != 200L) {
    stop("The local model could not read the question (HTTP ", response$status_code, ").", call. = FALSE)
  }
  content <- jsonlite::fromJSON(rawToChar(response$content), simplifyVector = FALSE)$message$content
  if (!is.character(content) || length(content) != 1L || !jsonlite::validate(content)) {
    stop("The local model did not return a valid intent.", call. = FALSE)
  }
  intent <- askCheckIntent(jsonlite::fromJSON(content, simplifyVector = FALSE))
  intent$model <- askModelInfo(model)
  intent
}

askCheckIntent <- function(x) {
  text <- function(v) if (is.character(v) && length(v) == 1L && !is.na(v)) trimws(v) else ""
  task <- text(x$task)
  if (!task %in% askTasks) stop("The local model returned an unknown task '", task, "'.", call. = FALSE)
  genes <- unlist(x$genes, use.names = FALSE)
  genes <- if (is.character(genes)) unique(trimws(genes[nzchar(trimws(genes))])) else character()
  organism <- text(x$organism)
  list(task = task, genes = genes,
       organism = if (organism %in% c("human", "mouse")) organism else "unknown",
       study = text(x$study), region = text(x$region), stage = text(x$stage),
       probe = text(x$probe), sample_type = text(x$sample_type), change_probe = isTRUE(x$change_probe))
}

askPlanContext <- function(plan) {
  slot <- function(name) paste(askOr(plan$slots[[name]]$value, ""), collapse = ",")
  paste0("Earlier plan: task=", plan$task, "; genes=", slot("genes"), "; study=", slot("study"),
         "; region=", slot("tissue"), "; probe=", slot("probe"), "; sample_type=", slot("sample_type"))
}

# --- deterministic resolution -------------------------------------------------

askSynonyms <- list(
  region = c("\u521d\u7ea7\u89c6\u89c9\u76ae\u5c42" = "visual", "\u89c6\u89c9\u76ae\u5c42" = "visual",
             "\u89c6\u76ae\u5c42" = "visual", "\u6795\u53f6" = "occipital", "\u6d77\u9a6c" = "hippocampus",
             "\u4e18\u8111" = "thalamus", "\u5c0f\u8111" = "cerebell", "\u7eb9\u72b6\u4f53" = "striatum",
             "\u674f\u4ec1\u6838" = "amygdal", "\u524d\u989d\u53f6" = "prefrontal",
             "\u542c\u89c9\u76ae\u5c42" = "auditory", "\u4f53\u611f\u76ae\u5c42" = "somatosensory",
             "\u8fd0\u52a8\u76ae\u5c42" = "motor", "\u989e\u53f6" = "temporal", "\u9876\u53f6" = "parietal",
             "\u76ae\u5c42" = "cortex", "V1" = "visual"),
  study = c("\u76ae\u80a4\u9ed1\u8272\u7d20\u7624" = "skin cutaneous melanoma",
            "\u8461\u8404\u819c\u9ed1\u8272\u7d20\u7624" = "uveal melanoma",
            "\u9ed1\u8272\u7d20\u7624" = "melanoma", "\u76ae\u80a4" = "skin", "\u8461\u8404\u819c" = "uveal",
            "\u80ba\u817a\u764c" = "lung adenocarcinoma", "\u80ba\u9cde\u764c" = "lung squamous",
            "\u4e73\u817a\u764c" = "breast", "\u80c3\u764c" = "stomach", "\u809d\u764c" = "liver",
            "\u80f6\u8d28\u6bcd\u7ec6\u80de\u7624" = "glioblastoma"),
  sample_type = c("\u8f6c\u79fb" = "Metastatic", "metasta" = "Metastatic",
                  "\u539f\u53d1" = "Primary Solid Tumor", "primary" = "Primary Solid Tumor"))

askTranslate <- function(text, table) {
  for (key in names(table)) if (grepl(key, text, ignore.case = TRUE)) return(table[[key]])
  tolower(trimws(text))
}

askOptions <- function(labels, details, values) {
  options <- data.frame(choice = seq_along(labels), label = labels, detail = details, stringsAsFactors = FALSE)
  options$value <- values
  rownames(options) <- NULL
  options
}

askPrenatal <- function(stage) grepl("\u80ce\u513f|\u4ea7\u524d|\u80da\u80ce|fetal|prenatal|embryo", stage, ignore.case = TRUE)

# BrainSpan labels whose early prenatal samples were dissected more broadly.
askBroaderLabels <- c(
  "primary visual cortex (striate cortex, area V1/17)" = "occipital neocortex",
  "primary auditory cortex (core)" = "temporal neocortex",
  "inferolateral temporal cortex (area TEv, area 20)" = "temporal neocortex",
  "posterior (caudal) superior temporal cortex (area 22c)" = "temporal neocortex",
  "primary motor cortex (area M1, area 4)" = "primary motor-sensory cortex (samples)",
  "primary somatosensory cortex (area S1, areas 3,1,2)" = "primary motor-sensory cortex (samples)",
  "posteroventral (inferior) parietal cortex" = "parietal neocortex")

# Keep only genes written in the question (or carried from the earlier plan).
askGroundGenes <- function(genes, question, previous_genes = character()) {
  tokens <- unlist(strsplit(question, "[^A-Za-z0-9_.-]+", perl = TRUE), use.names = FALSE)
  tokens <- c(sub("[.]+$", "", tokens), previous_genes)
  hit <- match(tolower(genes), tolower(tokens))
  list(genes = unique(tokens[hit[!is.na(hit)]]), dropped = genes[is.na(hit)])
}

askInferOrg <- function(genes, stated) {
  if (stated %in% c("human", "mouse")) return(list(value = stated, origin = "user"))
  if (length(genes) && all(grepl("^[A-Z][a-z0-9]+[a-z0-9]*$", genes)) && any(grepl("[a-z]", genes))) {
    return(list(value = "mouse", origin = "inferred", why = "the symbols use mouse capitalization"))
  }
  list(value = "human", origin = "inferred", why = "the symbols use human capitalization")
}

askQuestion <- function(text, options, field, state) {
  structure(list(text = text, options = options, field = field, state = state), class = "gk_question")
}

#' @export
print.gk_question <- function(x, ...) {
  cat(x$text, "\n", sep = "")
  if (NROW(x$options)) {
    shown <- if (nrow(x$options) > 15L) 12L else nrow(x$options)
    for (i in seq_len(shown)) {
      cat(sprintf("  %d. %s%s\n", x$options$choice[i], x$options$label[i],
                  if (nzchar(x$options$detail[i])) paste0("  (", x$options$detail[i], ")") else ""))
    }
    if (shown < nrow(x$options)) {
      cat("  ... ", nrow(x$options) - shown, " more in <this object>$options; you can also reply with the value.\n", sep = "")
    }
    cat("Reply with genAsk(\"<number>\", previous = <this object>).\n")
  } else {
    cat("Reply with genAsk(\"<your answer>\", previous = <this object>).\n")
  }
  if (length(x$state$notes)) cat(paste0("Note: ", x$state$notes, "\n"), sep = "")
  invisible(x)
}

askPlanId <- function(task, slots) {
  paste0("ask-", gsub("_", "-", task), "-", substr(digest::digest(lapply(slots, `[[`, "value")), 1L, 8L))
}

askFinish <- function(plan, state) {
  plan$plan_version <- askPlanVersion
  plan$id <- askPlanId(plan$task, plan$slots)
  plan$parent <- state$parent
  plan$model <- state$model
  plan$question <- state$question
  plan$notes <- state$notes
  plan$prechecks <- state$prechecks
  plan <- askNormalize(plan)
  askStopIfInvalid(plan)
  plan
}

askRecordPrecheck <- function(state, call, fields) {
  entry <- list(call = call, fields = fields)
  if (!any(vapply(state$prechecks, identical, logical(1), entry))) state$prechecks <- c(state$prechecks, list(entry))
  state
}

#' Ask a question and get a checked analysis plan
#'
#' Turn a Chinese or English request into a Genekitr plan with the local model
#' chosen by \code{setModel()}. The model only reads the request; Genekitr
#' checks genes, species, cohorts, region labels and probes against its data
#' catalogs and asks one question when a choice would change the result.
#' @param question The request, such as
#'   \code{"Where is TCF7L2 expressed in the fetal human brain?"}, or the
#'   answer to a question returned by an earlier call.
#' @param previous Optional earlier plan, result or question to refine or
#'   answer. Answers to a question are matched by number or by option text
#'   without using the model.
#' @param run Run the plan with \code{runPlan()} and return the result.
#' @return A plan to inspect, edit or run, a \code{gk_question} that needs an
#'   answer, or \code{NULL} when the request is out of scope or the model is
#'   unavailable. With \code{run = TRUE}, a \code{runPlan()} result.
#' @details The question, tables and conversation stay on this computer. The
#'   local model runs through Ollama at 127.0.0.1. Catalog prechecks send only
#'   the gene symbols, cohort codes and probe IDs that the data source needs;
#'   they are listed in \code{plan$prechecks}. Genes are kept only when they
#'   are written in the request or carried from \code{previous}. Plans hide
#'   the question text when saved with \code{writePlan()}.
#'
#'   Supported requests: next steps for a gene list, human or mouse brain
#'   development expression, and same-sample methylation and RNA
#'   correlation in TCGA cohorts.
#' @seealso \code{\link{runPlan}()}, \code{\link{editPlan}()}, \code{\link{setModel}()}
#' @examples
#' \dontrun{
#' p <- genAsk("Where is TCF7L2 expressed in the fetal human brain?")
#' p
#' q <- genAsk("Only the visual cortex", previous = p)
#' p2 <- genAsk("2", previous = q)
#' runPlan(p2)
#' }
#' @export
genAsk <- function(question, previous = NULL, run = FALSE) {
  if (!is.character(question) || length(question) != 1L || is.na(question) || !nzchar(trimws(question)) ||
      nchar(question) > 2000L) {
    stop("'question' must be one nonempty request of up to 2,000 characters.", call. = FALSE)
  }
  question <- trimws(question)
  if (inherits(previous, "gk_result")) previous <- previous$plan
  out <- if (inherits(previous, "gk_question")) {
    askAnswer(question, previous)
  } else {
    if (!is.null(previous)) previous <- askAsPlan(previous)
    intent <- askIntent(question, previous)
    if (is.null(intent)) return(invisible(NULL))
    askResolve(intent, question, previous)
  }
  if (isTRUE(run) && inherits(out, "gk_plan")) return(runPlan(out))
  out
}

askAnswer <- function(answer, q) {
  state <- q$state
  if (identical(q$field, "genes")) {
    intent <- askIntent(paste(state$question, answer), NULL)
    if (is.null(intent)) return(invisible(NULL))
    return(askResolve(intent, paste(state$question, answer), NULL))
  }
  options <- q$options
  pick <- suppressWarnings(as.integer(answer))
  if (is.na(pick)) {
    english <- askTranslate(answer, c(askSynonyms$study, askSynonyms$region))
    hits <- which(grepl(tolower(answer), tolower(options$label), fixed = TRUE) |
                    grepl(english, tolower(options$label), fixed = TRUE))
    if (length(hits) != 1L) {
      message("Reply with one of the option numbers.")
      return(q)
    }
    pick <- options$choice[hits]
  }
  if (!pick %in% options$choice) {
    message("Choose a number from 1 to ", max(options$choice), ".")
    return(q)
  }
  value <- options$value[[match(pick, options$choice)]]
  target <- if (identical(q$field, "genes_one")) "genes" else q$field
  state$intent[[target]] <- value
  state$origin[[target]] <- "answer"
  askBuild(state)
}

# Context values follow the same rule as genes: keep a model value only when it
# is written in the request, and fill values the model missed by scanning the
# request with the synonym tables.
askGroundContext <- function(intent, question) {
  notes <- character()
  written <- function(value) nzchar(value) && grepl(value, question, fixed = TRUE)
  for (field in c("study", "region", "stage", "probe", "sample_type")) {
    if (nzchar(intent[[field]]) && !written(intent[[field]])) {
      notes <- c(notes, paste0("Ignored ", field, " '", intent[[field]], "': not written in the request."))
      intent[[field]] <- ""
    }
  }
  first_key <- function(table) {
    keys <- names(table)[vapply(names(table), function(k) grepl(k, question, ignore.case = TRUE), logical(1))]
    if (length(keys)) regmatches(question, regexpr(keys[1], question, ignore.case = TRUE)) else ""
  }
  if (!nzchar(intent$region)) intent$region <- first_key(askSynonyms$region)
  if (!nzchar(intent$study)) {
    intent$study <- first_key(askSynonyms$study)
    if (!nzchar(intent$study)) {
      codes <- regmatches(question, gregexpr("\\b(TCGA[-_ ]?)?[A-Z]{2,5}\\b", question, perl = TRUE))[[1]]
      codes <- codes[toupper(sub("^TCGA[-_ ]?", "", codes)) %in% listStudies()$study]
      if (length(codes)) intent$study <- codes[1]
    }
  }
  if (!nzchar(intent$stage) && askPrenatal(question)) {
    intent$stage <- regmatches(question, regexpr("\u80ce\u513f|\u4ea7\u524d|\u80da\u80ce|fetal|prenatal|embryo",
                                                 question, ignore.case = TRUE))
  }
  if (!nzchar(intent$probe)) {
    probe <- regmatches(question, regexpr("cg[0-9]{8}", question))
    if (length(probe)) intent$probe <- probe
  }
  if (!nzchar(intent$sample_type)) intent$sample_type <- first_key(askSynonyms$sample_type)
  if (!intent$change_probe) {
    intent$change_probe <- grepl("\u6362\u4e00\u4e2a\u63a2\u9488|\u6362\u4e2a\u63a2\u9488|another probe|different probe",
                                 question, ignore.case = TRUE)
  }
  intent$notes <- notes
  intent
}

askResolve <- function(intent, question, previous) {
  intent <- askGroundContext(intent, question)
  previous_genes <- if (!is.null(previous)) previous$slots$genes$value else character()
  grounded <- askGroundGenes(intent$genes, question, previous_genes)
  notes <- c(if (length(grounded$dropped)) {
    paste0("Ignored gene ", paste(grounded$dropped, collapse = ", "), ": not written in the request.")
  }, intent$notes)
  task <- intent$task
  if (task == "refine" || (!is.null(previous) && task %in% c("clarify", previous$task) && !length(grounded$genes))) {
    if (is.null(previous)) task <- "clarify" else return(askRefine(intent, previous, notes, question))
  }
  if (task == "unsupported") {
    message("This request is outside what genAsk() can plan. Supported: next steps for a gene list, ",
            "brain development expression, and methylation-RNA correlation in TCGA cohorts.")
    return(invisible(NULL))
  }
  genes <- grounded$genes
  if (task == "clarify" || !length(genes)) {
    return(askQuestion("Which genes should I use? Write the gene symbols.", NULL, "genes",
                       list(question = question, notes = notes)))
  }
  org <- askInferOrg(genes, intent$organism)
  state <- list(task = task, question = question, notes = notes, model = intent$model,
                parent = if (!is.null(previous)) previous$id,
                intent = list(genes = genes, org = org$value, study = intent$study, region = intent$region,
                              stage = intent$stage, probe = intent$probe,
                              sample_type = askSampleType(intent$sample_type)),
                origin = list(genes = "user", org = org$origin, org_why = org$why))
  if (task == "meth_rna" && nzchar(intent$probe)) state$origin$probe <- "user"
  askBuild(state)
}

askSampleType <- function(text) {
  if (!nzchar(text)) return("")
  for (key in names(askSynonyms$sample_type)) {
    if (grepl(key, text, ignore.case = TRUE)) return(askSynonyms$sample_type[[key]])
  }
  ""
}

askBuild <- function(state) {
  switch(state$task,
         explore = askBuildExplore(state),
         dev_expression = askBuildDev(state),
         meth_rna = askBuildMeth(state),
         stop("Unsupported task.", call. = FALSE))
}

askBuildExplore <- function(state) {
  i <- state$intent
  other <- if (i$org == "mouse") "human" else "mouse"
  plan <- list(
    task = "explore", title = paste0("What can I do next with ", paste(i$genes, collapse = ", "), "?"),
    slots = list(genes = list(value = i$genes, origin = "user"),
                 org = list(value = i$org, origin = state$origin$org, why = state$origin$org_why),
                 counterpart_genes = list(value = askCounterpartGenes(i$genes, i$org),
                                          origin = "counterpart by gene symbol; verify orthology")),
    steps = list(
      list(id = "ids", call = "transId", args = list(id = "{genes}", transTo = "entrez", org = "{org}")),
      list(id = "status_self", call = "genExpr",
           args = list(id = "{genes}", atlas = "dev", org = "{org}", output = "status")),
      list(id = "status_other", call = "genExpr",
           args = list(id = "{counterpart_genes}", atlas = "dev", org = other, output = "status"))),
    main = "ids")
  askFinish(plan, state)
}

askBuildDev <- function(state) {
  i <- state$intent
  if (i$org == "mouse") {
    plan <- askTemplateDev(i$genes, "mouse", askOr(state$parent, "ask"), "dev", "user")
    plan$slots$org$origin <- state$origin$org
    if (nzchar(i$region)) state$notes <- c(state$notes, "Region filters are not yet available for the mouse atlas.")
    return(askFinish(unclass(plan), state))
  }
  prenatal <- askPrenatal(i$stage)
  slots <- list(genes = list(value = i$genes, origin = "user"),
                org = list(value = "human", origin = state$origin$org))
  keep <- list()
  if (prenatal) {
    slots$stage_suffix <- list(value = "pcw", origin = "user", text = i$stage)
    keep <- c(keep, list(list(column = "stage", op = "ends_with", value = "{stage_suffix}")))
  }
  tissue <- i$tissue
  if (is.null(tissue) && nzchar(i$region)) {
    data <- suppressMessages(genExpr(i$genes, atlas = "dev", org = "human", output = "full"))
    state <- askRecordPrecheck(state, "genExpr(atlas = 'dev')", paste(i$genes, collapse = "|"))
    if (prenatal) data <- data[endsWith(data$stage, "pcw"), , drop = FALSE]
    labels <- unique(data$group)
    pattern <- askTranslate(i$region, askSynonyms$region)
    matched <- labels[grepl(pattern, labels, ignore.case = TRUE)]
    coverage <- function(label) {
      d <- data[data$group == label, , drop = FALSE]
      d <- d[order(askStageDays(d$stage)), , drop = FALSE]
      paste0(d$stage[1], " to ", d$stage[nrow(d)], ", ", length(unique(d$stage)), " stages, max donors ",
             max(d$donors))
    }
    if (length(matched) == 1L) {
      broader <- unname(askBroaderLabels[matched])
      if (prenatal && !is.na(broader) && broader %in% labels &&
          min(askStageDays(data$stage[data$group == broader])) < min(askStageDays(data$stage[data$group == matched]))) {
        options <- askOptions(c(paste("Only", matched), paste(matched, "+", broader)),
                              c(coverage(matched), paste0(broader, ": ", coverage(broader))),
                              list(matched, c(matched, broader)))
        return(askQuestion(paste0("Early samples are only labeled '", broader, "', which includes ", matched,
                                  ". Include them, shown as a separate label?"), options, "tissue", state))
      }
      tissue <- matched
      state$origin$tissue <- "user"
    } else {
      candidates <- if (length(matched)) matched else labels
      labels_out <- candidates
      details <- unname(vapply(candidates, coverage, character(1)))
      values <- as.list(candidates)
      if (length(candidates) > 1L && length(matched)) {
        labels_out <- c(labels_out, "All of these, shown separately")
        details <- c(details, "")
        values <- c(values, list(candidates))
      }
      options <- askOptions(labels_out, details, values)
      text <- if (length(matched)) {
        paste0("'", i$region, "' matches ", length(matched), " BrainSpan regions. Which one?")
      } else paste0("No BrainSpan region matches '", i$region, "'. Which region?")
      return(askQuestion(text, options, "tissue", state))
    }
  }
  if (!is.null(tissue)) {
    slots$tissue <- list(value = tissue, origin = askOr(state$origin$tissue, "answer"),
                         text = if (nzchar(i$region)) i$region)
    keep <- c(list(list(column = "group", op = "in", value = "{tissue}")), keep)
  }
  steps <- list(list(id = "s1", call = "genExpr", args = list(id = "{genes}", atlas = "dev", org = "{org}",
                                                              output = "full")))
  if (length(keep)) steps <- c(steps, list(list(id = "s2", from = "s1", keep = keep)))
  plan <- list(task = "dev_expression", title = paste0(paste(i$genes, collapse = ", "), " in human brain development (BrainSpan)"),
               slots = slots, steps = steps, main = steps[[length(steps)]]$id)
  askFinish(plan, state)
}

askProbeOrder <- c("TSS200", "TSS1500", "5'UTR", "1stExon", "Body", "3'UTR")

askBuildMeth <- function(state) {
  i <- state$intent
  if (length(i$genes) != 1L) {
    options <- askOptions(i$genes, rep("", length(i$genes)), as.list(i$genes))
    return(askQuestion("Methylation and RNA are compared for one gene at a time. Which gene?", options, "genes_one", state))
  }
  gene <- toupper(i$genes)
  # Cohort
  if (is.null(i$study_code)) {
    catalog <- listStudies()
    code <- toupper(sub("^TCGA[-_ ]?", "", i$study, ignore.case = TRUE))
    if (nzchar(code) && code %in% catalog$study) {
      i$study_code <- code
      state$origin$study <- if (identical(code, i$study)) "user" else "repaired"
    } else {
      query <- if (nzchar(i$study)) askTranslate(i$study, askSynonyms$study) else ""
      hits <- if (nzchar(query)) suppressMessages(listStudies(query)) else catalog
      if (NROW(hits) == 1L) {
        i$study_code <- hits$study
        state$origin$study <- "user"
      } else {
        if (!NROW(hits)) hits <- catalog
        options <- askOptions(paste(hits$study, hits$name), rep("", nrow(hits)), as.list(hits$study))
        state$intent <- i
        text <- if (nzchar(i$study)) paste0("'", i$study, "' matches ", nrow(hits), " TCGA cohorts. Which one?") else
          "Which TCGA cohort?"
        return(askQuestion(text, options, "study_code", state))
      }
    }
  }
  # Probe
  probes <- suppressMessages(genMut(gene, study = i$study_code, output = "probes"))
  state <- askRecordPrecheck(state, "genMut(output = 'probes')", paste0(gene, "; ", i$study_code))
  ids <- unique(probes$probe)
  ids <- ids[order(match(probes$region[match(ids, probes$probe)], askProbeOrder, nomatch = 99L), ids)]
  pair_text <- function(id) {
    d <- probes[probes$probe == id, , drop = FALSE]
    if (nzchar(i$sample_type)) d <- d[d$sample_type == i$sample_type, , drop = FALSE]
    paste0(ifelse(is.na(d$region[1]), "unannotated", d$region[1]), "; paired ", paste(paste(d$sample_type, d$paired_n), collapse = ", "))
  }
  previous_probe <- i$previous_probe
  needs_probe <- !nzchar(i$probe) || isTRUE(i$change_probe) && identical(i$probe, previous_probe)
  if (nzchar(i$probe) && !needs_probe && !(i$probe %in% ids)) {
    state$notes <- c(state$notes, paste0(i$probe, " is not an HM450 probe for ", gene, " in ", i$study_code, "."))
    needs_probe <- TRUE
  }
  if (needs_probe) {
    choices <- setdiff(ids, previous_probe)
    if (!length(choices)) stop("No HM450 probes are available for ", gene, " in ", i$study_code, ".", call. = FALSE)
    options <- askOptions(choices, unname(vapply(choices, pair_text, character(1))), as.list(choices))
    i$change_probe <- FALSE
    i$previous_probe <- NULL
    state$intent <- i
    text <- if (!is.null(previous_probe)) "Which probe instead?" else
      paste0(gene, " has ", length(choices), " HM450 probes in ", i$study_code,
             ", listed by position. Which probe?")
    return(askQuestion(text, options, "probe", state))
  }
  slots <- list(genes = list(value = gene, origin = "user"),
                study = list(value = i$study_code, origin = askOr(state$origin$study, "answer"),
                             text = if (nzchar(i$study)) i$study),
                probe = list(value = i$probe, origin = askOr(state$origin$probe, "answer")))
  steps <- list(list(id = "s1", call = "genMut", args = list(id = "{genes}", study = "{study}", expr = "{genes}",
                                                            meth = "{probe}")))
  if (nzchar(i$sample_type)) {
    slots$sample_type <- list(value = i$sample_type, origin = "user")
    steps <- c(steps, list(
      list(id = "s2", from = "s1", keep = list(list(column = "sample_type", op = "equals", value = "{sample_type}"))),
      list(id = "s3", call = "genCor", args = list(data = list(step = "s2"), x = "methylation_{probe}",
                                                   y = "expression_{genes}"))))
  } else {
    steps <- c(steps, list(list(id = "s2", call = "genCor", seed = 247L,
                                args = list(data = list(step = "s1"), x = "methylation_{probe}",
                                            y = "expression_{genes}", by = "sample_type"),
                                note = "Sample types differ in composition, so they are analyzed separately")))
  }
  plan <- list(task = "meth_rna", title = paste0(gene, " methylation and RNA in TCGA ", i$study_code),
               slots = slots, steps = steps, main = steps[[length(steps)]]$id)
  askFinish(plan, state)
}

askRefine <- function(intent, previous, notes, question) {
  value <- function(name) previous$slots[[name]]$value
  state <- list(task = previous$task, question = question, notes = notes, model = intent$model,
                parent = previous$id, origin = list(org = askOr(previous$slots$org$origin, "user")))
  if (previous$task == "dev_expression") {
    state$intent <- list(genes = value("genes"), org = "human", study = "", probe = "", sample_type = "",
                         region = if (nzchar(intent$region)) intent$region else "",
                         stage = if (!is.null(value("stage_suffix"))) "fetal" else intent$stage)
    if (!nzchar(intent$region) && !is.null(value("tissue"))) state$intent$tissue <- value("tissue")
    return(askBuildDev(state))
  }
  if (previous$task == "meth_rna") {
    sample_type <- askSampleType(intent$sample_type)
    state$intent <- list(genes = value("genes"), org = "human", study = value("study"), study_code = value("study"),
                         region = "", stage = "",
                         probe = if (nzchar(intent$probe)) intent$probe else value("probe"),
                         sample_type = if (nzchar(sample_type)) sample_type else askOr(value("sample_type"), ""),
                         change_probe = intent$change_probe && !nzchar(intent$probe),
                         previous_probe = if (intent$change_probe && !nzchar(intent$probe)) value("probe"))
    state$origin$study <- previous$slots$study$origin
    state$origin$probe <- if (nzchar(intent$probe)) "user" else previous$slots$probe$origin
    return(askBuildMeth(state))
  }
  message("This plan cannot be refined in words yet. Use editPlan().")
  invisible(NULL)
}
