# genAsk(): a local model turns a question into an intent; R does the rest.
#
# The model only copies values from the question into a fixed schema. Gene
# grounding, species, catalog matching, conditions, prechecks, clarifying
# questions and plan construction are deterministic R code, and every plan
# goes through checkPlan() before it is returned.
#
# Every condition written in the request either enters the plan as a slot or
# is raised with the user: a question when a choice is needed, or a
# "not applied" record when the user continues without it.

askTasks <- c("explore", "dev_expression", "meth_rna", "refine", "clarify", "unsupported")
askTextFields <- c("study", "region", "stage", "probe", "sample_type", "other_condition")

askIntentSchema <- function() {
  props <- list(task = list(type = "string", enum = askTasks),
                genes = list(type = "array", items = list(type = "string")),
                organism = list(type = "string", enum = c("human", "mouse", "unknown")),
                study = list(type = "string"), region = list(type = "string"), stage = list(type = "string"),
                probe = list(type = "string"), sample_type = list(type = "string"),
                other_condition = list(type = "string"), change_probe = list(type = "boolean"))
  list(type = "object", additionalProperties = FALSE, required = names(props), properties = props)
}

askIntentInstructions <- paste(
  "Convert one Chinese or English request into the JSON schema. Copy values from the request; do not invent them.",
  "Tasks: explore = the user names genes and asks what to do next.",
  "dev_expression = RNA expression across brain regions or developmental ages.",
  "meth_rna = correlation of DNA methylation and RNA in the same tumor samples.",
  "refine = the request changes an earlier plan (shown as 'Earlier plan'), e.g. only one region, age, sample type or probe.",
  "clarify = a supported task but no gene is named. unsupported = any other task.",
  "genes: copy every gene symbol written in the request exactly as written. Never add genes that are not written.",
  "Cohort codes, probe IDs and atlas names are not genes.",
  "organism: human or mouse only when the request says so (\u4eba, \u4eba\u7c7b, human, \u5c0f\u9f20, mouse), otherwise unknown.",
  "study: copy the cancer or cohort words as written (e.g. \u9ed1\u8272\u7d20\u7624, SKCM). region: copy brain region or body site words.",
  "stage: copy age words such as \u80ce\u513f, adult, 16 pcw or 12\u523024\u5468. probe: copy a cg probe ID if written.",
  "sample_type: copy words such as \u8f6c\u79fb\u7076, primary tumor or recurrent.",
  "other_condition: copy any other restriction on samples or subjects, such as mutation status, sex,",
  "tumor stage or treatment. change_probe: true when asked to switch to another probe.",
  "Use empty strings for absent values. Return JSON only.")

# Examples use other genes and contexts than the acceptance cases.
askIntentExamples <- function() {
  e <- function(question, task, genes = character(), organism = "unknown", study = "", region = "", stage = "",
                probe = "", sample_type = "", other_condition = "", change_probe = FALSE, context = NULL) {
    list(question = if (is.null(context)) question else paste0(question, "\n", context),
         answer = list(task = task, genes = I(genes), organism = organism, study = study, region = region,
                       stage = stage, probe = probe, sample_type = sample_type, other_condition = other_condition,
                       change_probe = change_probe))
  }
  list(
    e("Where is SOX2 expressed in the developing human brain?", "dev_expression", "SOX2", "human"),
    e("\u770b PAX6 \u5728\u4eba\u80ce\u513f\u6d77\u9a6c\u7684\u8868\u8fbe", "dev_expression", "PAX6", "human", region = "\u6d77\u9a6c", stage = "\u80ce\u513f"),
    e("Show NEUROD2 in adult human striatum", "dev_expression", "NEUROD2", "human", region = "striatum",
      stage = "adult"),
    e("\u5728\u4e73\u817a\u764c\u91cc\u770b ERBB2 \u7684 cg18655689 \u7532\u57fa\u5316\u548c RNA \u662f\u5426\u76f8\u5173", "meth_rna", "ERBB2", study = "\u4e73\u817a\u764c",
      probe = "cg18655689"),
    e("Correlate MLH1 methylation with RNA in colon cancer, women only", "meth_rna", "MLH1",
      study = "colon cancer", other_condition = "women only"),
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

# Call the local model at 127.0.0.1. Returns NULL with a message when it is unavailable.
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
                                 list(role = "assistant",
                                      content = as.character(jsonlite::toJSON(ex$answer, auto_unbox = TRUE)))))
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
  out <- list(task = task, genes = genes, organism = if (organism %in% c("human", "mouse")) organism else "unknown",
              change_probe = isTRUE(x$change_probe))
  for (field in askTextFields) out[[field]] <- text(x[[field]])
  out
}

askPlanContext <- function(plan) {
  slot <- function(name) paste(askOr(plan$slots[[name]]$value, ""), collapse = ",")
  paste0("Earlier plan: task=", plan$task, "; genes=", slot("genes"), "; study=", slot("study"),
         "; region=", slot("tissue"), "; probe=", slot("probe"), "; sample_type=", slot("sample_type"))
}

# --- catalogs, synonyms and text matching --------------------------------------

askCache <- new.env(parent = emptyenv())

# Donors per BrainSpan region label and age, bundled so that planning needs no query.
askBrainSpanCoverage <- function() {
  if (is.null(askCache$brainspan)) {
    path <- system.file("extdata", "ask", "brainspan-coverage.csv", package = "genekitr")
    askCache$brainspan <- utils::read.csv(path, comment.char = "#", stringsAsFactors = FALSE)
  }
  askCache$brainspan
}

askMouseStages <- c("E11.5", "E13.5", "E15.5", "E18.5", "P4", "P14", "P28", "P56")

askSynonyms <- list(
  region = c("\u521d\u7ea7\u89c6\u89c9\u76ae\u5c42" = "visual", "\u89c6\u89c9\u76ae\u5c42" = "visual", "\u89c6\u76ae\u5c42" = "visual", "\u6795\u53f6" = "occipital",
             "\u6d77\u9a6c" = "hippocampus", "\u4e0b\u4e18\u8111" = "hypothalam", "\u4e18\u8111" = "thalamus", "\u5c0f\u8111" = "cerebell",
             "\u7eb9\u72b6\u4f53" = "striatum", "\u674f\u4ec1\u6838" = "amygdal", "\u524d\u989d\u53f6" = "prefrontal", "\u542c\u89c9\u76ae\u5c42" = "auditory",
             "\u4f53\u611f\u76ae\u5c42" = "somatosensory", "\u8fd0\u52a8\u76ae\u5c42" = "motor", "\u989e\u53f6" = "temporal", "\u9876\u53f6" = "parietal",
             "\u76ae\u5c42" = "cortex", "V1" = "visual", "visual cortex" = "visual", "occipital" = "occipital",
             "hippocamp" = "hippocampus", "hypothalam" = "hypothalam", "thalamus" = "thalamus",
             "cerebell" = "cerebell", "striatum" = "striatum", "amygdal" = "amygdal", "prefrontal" = "prefrontal",
             "auditory cortex" = "auditory", "somatosensory" = "somatosensory", "motor cortex" = "motor",
             "temporal" = "temporal", "parietal" = "parietal", "cortex" = "cortex"),
  study = c("\u76ae\u80a4\u9ed1\u8272\u7d20\u7624" = "skin cutaneous melanoma", "\u8461\u8404\u819c\u9ed1\u8272\u7d20\u7624" = "uveal melanoma",
            "\u9ed1\u8272\u7d20\u7624" = "melanoma", "\u76ae\u80a4" = "skin", "\u8461\u8404\u819c" = "uveal",
            "\u80ba\u817a\u764c" = "lung adenocarcinoma", "\u80ba\u9cde\u764c" = "lung squamous", "\u4e73\u817a\u764c" = "breast",
            "\u80c3\u764c" = "stomach", "\u809d\u764c" = "liver", "\u80f6\u8d28\u6bcd\u7ec6\u80de\u7624" = "glioblastoma", "\u7ed3\u80a0\u764c" = "colon"),
  sample_type = c("\u8f6c\u79fb" = "Metastatic", "metasta" = "Metastatic",
                  "\u539f\u53d1" = "Primary Solid Tumor", "primary" = "Primary Solid Tumor",
                  "\u590d\u53d1" = "Recurrent Solid Tumor", "recurren" = "Recurrent Solid Tumor",
                  "\u6b63\u5e38\u7ec4\u7ec7" = "Solid Tissue Normal", "\u764c\u65c1" = "Solid Tissue Normal",
                  "normal tissue" = "Solid Tissue Normal", "adjacent normal" = "Solid Tissue Normal",
                  "solid tissue normal" = "Solid Tissue Normal"))

askTcgaTypes <- c("Primary Solid Tumor", "Metastatic", "Recurrent Solid Tumor", "Solid Tissue Normal")

# Restrictions on samples or subjects that these plans cannot filter by.
askConditionPattern <- paste0(
  "\u8111\u8f6c\u79fb|\u80ba\u8f6c\u79fb|\u809d\u8f6c\u79fb|\u9aa8\u8f6c\u79fb|\u6dcb\u5df4\u7ed3\u8f6c\u79fb|",
  "(brain|lung|liver|bone|lymph node) metasta[a-z]*|",
  "\u7a81\u53d8|\u91ce\u751f\u578b|\u7537\u6027|\u5973\u6027|\u5438\u70df|\u5316\u7597|\u514d\u75ab\u6cbb\u7597|\u6cbb\u7597|[IV]+\u671f|[\u4e00\u4e8c\u4e09\u56db]\u671f|",
  "\\bmutat[a-z]*|\\bmutant|wild[- ]?type|\\bmales?\\b|\\bfemales?\\b|\\bmen\\b|\\bwomen\\b|smok[a-z]*|",
  "\\btreated\\b|treatment|therapy|\\bstage [IV]+\\b")

askNegation <- paste0("excluding|exclude|except|without|other than|\\bnot\\b|\\bno\\b|",
                      "\u6392\u9664|\u9664\u4e86|\u9664\u53bb|\u53bb\u6389|\u53bb\u9664|\u5254\u9664|\u4e0d\u542b|\u4e0d\u5305\u62ec|\u4e0d\u770b|\u4e0d\u8981|\u975e$")

# Find a synonym key in text, longest key first, so that "hypothalamus" is not read as "thalamus".
askMatchKey <- function(text, table) {
  keys <- names(table)[order(-nchar(names(table)))]
  for (key in keys) if (grepl(key, text, ignore.case = TRUE)) return(key)
  ""
}

askTranslate <- function(text, table) {
  key <- askMatchKey(text, table)
  if (nzchar(key)) table[[key]] else tolower(trimws(text))
}

# TRUE when a negation word comes shortly before 'term' in the same clause.
askNegated <- function(question, term) {
  if (!nzchar(term)) return(FALSE)
  pos <- regexpr(term, question, fixed = TRUE)
  if (pos < 1L) pos <- regexpr(tolower(term), tolower(question), fixed = TRUE)
  if (pos < 1L) return(FALSE)
  prefix <- substr(question, max(1L, pos - 16L), pos - 1L)
  prefix <- sub("^.*[,\uff0c;\uff1b\u3002:\uff1a]", "", prefix)
  grepl(askNegation, trimws(prefix, "left"), ignore.case = TRUE, perl = TRUE)
}

# Region names that contain sample-type words, such as "primary visual cortex".
askStripRegions <- function(text) {
  gsub("primary\\s+(visual|motor|auditory|somatosensory)", "", text, ignore.case = TRUE)
}

# Sample types written in the request, with whether each is excluded.
askSampleTerms <- function(text) {
  text <- askStripRegions(text)
  keys <- names(askSynonyms$sample_type)[order(-nchar(names(askSynonyms$sample_type)))]
  out <- data.frame(type = character(), negated = logical(), stringsAsFactors = FALSE)
  for (key in keys) {
    hit <- regmatches(text, regexpr(key, text, ignore.case = TRUE))
    type <- askSynonyms$sample_type[[key]]
    if (length(hit) && !type %in% out$type) {
      out <- rbind(out, data.frame(type = type, negated = askNegated(text, hit), stringsAsFactors = FALSE))
    }
  }
  out
}

# A short phrase for an unsupported condition, such as "BRAF mutant" or "women".
askConditionPhrase <- function(question) {
  gene_status <- paste0("[A-Za-z0-9]+[-\\s]*(\u7a81\u53d8|\u91ce\u751f\u578b|mutant|mutated|mutation|wild[- ]?type)|",
                        "(mutant|mutated|wild[- ]?type)\\s+[A-Za-z0-9]+")
  for (pattern in c(gene_status, paste0("(", askConditionPattern, ")(\\s*only)?"))) {
    hit <- regmatches(question, regexpr(pattern, question, ignore.case = TRUE, perl = TRUE))
    if (length(hit)) return(trimws(hit))
  }
  ""
}

askOptions <- function(labels, details, values) {
  options <- data.frame(choice = seq_along(labels), label = labels, detail = details, stringsAsFactors = FALSE)
  options$value <- values
  rownames(options) <- NULL
  options
}

# --- stage conditions ----------------------------------------------------------

# Human periods follow Kang et al. 2011 (Nature 478:483); BrainSpan ages end at 40 years.
askPeriods <- list(
  human = list(
    prenatal = list(words = "\u80ce\u513f|\u4ea7\u524d|\u80da\u80ce|fetal|fetus|prenatal|embryo", label = "Prenatal (8 to 37 pcw)",
                    keep = function(s) endsWith(s, "pcw"), why = "BrainSpan prenatal ages (post-conception weeks)"),
    postnatal = list(words = "\u51fa\u751f\u540e|\u4ea7\u540e|\u751f\u540e|postnatal|after birth", label = "Postnatal (4 mos to 40 yrs)",
                     keep = function(s) !endsWith(s, "pcw"), why = "all BrainSpan ages after birth"),
    infancy = list(words = "\u5a74\u513f|infan", label = "Infancy (birth to < 1 yr)",
                   keep = function(s) endsWith(s, "mos"), why = "Kang et al. 2011 period: birth to 1 year"),
    childhood = list(words = "\u513f\u7ae5|\u7ae5\u5e74|child", label = "Childhood (1 to 11 yrs)",
                     keep = function(s) endsWith(s, "yrs") & askStageDays(s) < askStageDays("12 yrs"),
                     why = "Kang et al. 2011 periods: 1 to 11 years"),
    adolescence = list(words = "\u9752\u5c11\u5e74|\u9752\u6625\u671f|adolescen", label = "Adolescence (12 to 19 yrs)",
                       keep = function(s) endsWith(s, "yrs") & askStageDays(s) >= askStageDays("12 yrs") &
                         askStageDays(s) < askStageDays("20 yrs"),
                       why = "Kang et al. 2011 period: 12 to 19 years"),
    adulthood = list(words = "\u6210\u4eba|\u6210\u5e74|adult", label = "Adulthood (20 to 40 yrs)",
                     keep = function(s) endsWith(s, "yrs") & askStageDays(s) >= askStageDays("20 yrs"),
                     why = "Kang et al. 2011 periods: 20 years and older")),
  mouse = list(
    prenatal = list(words = "\u80ce\u513f|\u4ea7\u524d|\u80da\u80ce|\u80da\u671f|embryo|prenatal|fetal", label = "Embryonic (E11.5 to E18.5)",
                    keep = function(s) startsWith(s, "E"), why = "Allen embryonic ages"),
    postnatal = list(words = "\u51fa\u751f\u540e|\u4ea7\u540e|\u751f\u540e|postnatal|after birth", label = "Postnatal (P4 to P56)",
                     keep = function(s) startsWith(s, "P"), why = "Allen postnatal ages"),
    adulthood = list(words = "\u6210\u5e74|\u6210\u9f20|adult", label = "Adult (P56)", keep = function(s) s == "P56",
                     why = "the Allen Developing Mouse Brain Atlas uses P56 as its adult age")))

askHumanUnit <- "(pcw|weeks?|wks?|months?|mos?|yrs?|years?)(?![A-Za-z])|\u5468|\u4e2a\u6708|\u6708\u9f84|\u5c81"
askStageNumber <- paste0("(?<![A-Za-z0-9.])[0-9]+(\\.[0-9]+)?\\s*(", askHumanUnit, ")?",
                         "\\s*(\u5230|\u81f3|-|~|to)\\s*[0-9]+(\\.[0-9]+)?\\s*(", askHumanUnit, ")|",
                         "(?<![A-Za-z0-9.])[0-9]+(\\.[0-9]+)?\\s*(", askHumanUnit, ")")
askStageBound <- "\u4ee5\u4e0a|\u4ee5\u4e0b|\u4e4b\u540e|\u4e4b\u524d|\u4ee5\u540e|\u4ee5\u524d|or older|or younger|and older|and above|and younger"
askStagePrefix <- "(over|above|after|before|under|below|older than|younger than|at least|at most)\\s+"

# The stage words in a request, such as "fetal", "12 pcw" or "after P14".
askStagePhrase <- function(question) {
  number <- paste0("(", askStagePrefix, ")?(", askStageNumber, ")\\s*(", askStageBound, ")?")
  hit <- regmatches(question, regexpr(number, question, ignore.case = TRUE, perl = TRUE))
  if (!length(hit)) {
    hit <- regmatches(question, regexpr(paste0("(", askStagePrefix, ")?\\b[EP][0-9]+(\\.5)?\\b\\s*(",
                                               askStageBound, ")?"), question, perl = TRUE))
  }
  if (!length(hit)) {
    words <- paste(unique(c(vapply(askPeriods$human, `[[`, "", "words"), vapply(askPeriods$mouse, `[[`, "", "words"))),
                   collapse = "|")
    hit <- regmatches(question, regexpr(words, question, ignore.case = TRUE))
  }
  if (length(hit)) trimws(hit) else ""
}

askStageValues <- function(text, org) {
  if (org == "mouse") {
    return(askStageDays(regmatches(text, gregexpr("\\b[EP][0-9]+(\\.5)?\\b", text, perl = TRUE))[[1]]))
  }
  hits <- regmatches(text, gregexpr(paste0("(?<![A-Za-z0-9.])[0-9]+(\\.[0-9]+)?\\s*(", askHumanUnit, ")?"), text,
                                    perl = TRUE, ignore.case = TRUE))[[1]]
  hits <- trimws(hits)
  if (!length(hits)) return(numeric())
  numbers <- as.numeric(sub("^([0-9.]+).*$", "\\1", hits))
  units <- tolower(trimws(sub("^[0-9.]+", "", hits)))
  # "12 to 24 weeks": a number without a unit takes the unit that follows it.
  for (k in rev(seq_along(units))) if (!nzchar(units[k]) && k < length(units)) units[k] <- units[k + 1L]
  if (!all(nzchar(units))) return(numeric())
  ifelse(grepl("^(pcw|\u5468|week|wk)", units), numbers * 7,
         ifelse(grepl("^(\u4e2a\u6708|\u6708\u9f84|mo|month)", units), 280 + numbers * 30.44, 280 + numbers * 365.25))
}

# Resolve stage words to catalog ages. Returns NULL when the words cannot be read.
askResolveStage <- function(text, org, stages, negated = FALSE) {
  if (!nzchar(text)) return(NULL)
  values <- askStageValues(text, org)
  days <- askStageDays(stages)
  out <- NULL
  if (length(values)) {
    lo <- min(values)
    hi <- max(values)
    if (length(values) == 1L) {
      if (grepl("\u4ee5\u4e0a|\u4e4b\u540e|\u4ee5\u540e|older|after|over|above|at least", text, ignore.case = TRUE)) hi <- Inf
      if (grepl("\u4ee5\u4e0b|\u4e4b\u524d|\u4ee5\u524d|younger|before|under|below|at most", text, ignore.case = TRUE)) lo <- -Inf
    }
    out <- list(stages = stages[days >= lo - 0.5 & days <= hi + 0.5], text = text,
                why = if (lo == hi) "the written age" else "catalog ages within the written range")
  } else {
    periods <- askPeriods[[org]]
    for (name in names(periods)) {
      if (grepl(periods[[name]]$words, text, ignore.case = TRUE)) {
        out <- list(stages = stages[periods[[name]]$keep(stages)], text = text, why = periods[[name]]$why,
                    period = name)
        break
      }
    }
  }
  if (!is.null(out) && negated) {
    out <- list(stages = setdiff(stages, out$stages), text = text, why = paste("all ages except", out$why))
  }
  out
}

askStageQuestion <- function(org, stages, state, reason) {
  periods <- askPeriods[[org]]
  values <- lapply(names(periods), function(name) {
    list(stages = stages[periods[[name]]$keep(stages)], text = periods[[name]]$label, why = periods[[name]]$why,
         period = name)
  })
  values <- c(values, list(list(stages = NULL)))
  labels <- c(unname(vapply(periods, `[[`, "", "label")), "All ages")
  details <- vapply(values, function(v) if (is.null(v$stages)) "" else paste(length(v$stages), "ages"), "")
  askQuestion(reason, askOptions(labels, details, values), "stage_filter", state)
}

# --- shared helpers --------------------------------------------------------------

# Keep only genes written in the request (or carried from the earlier plan), and
# drop genes that only describe a condition, such as BRAF in "BRAF-mutant tumors".
askGroundGenes <- function(genes, question, previous_genes = character()) {
  tokens <- unlist(strsplit(question, "[^A-Za-z0-9_.-]+", perl = TRUE), use.names = FALSE)
  tokens <- c(sub("[.]+$", "", tokens), previous_genes)
  hit <- match(tolower(genes), tolower(tokens))
  kept <- unique(tokens[hit[!is.na(hit)]])
  marker <- "\\s*(\u7a81\u53d8|\u91ce\u751f\u578b|\u7f3a\u5931|\u6269\u589e|\u878d\u5408|-?mutant|-?mutated|mutation|wild[- ]?type|amplif|fusion)"
  in_condition <- kept[vapply(kept, function(g) {
    grepl(paste0("\\b", g, marker), question, ignore.case = TRUE, perl = TRUE) ||
      grepl(paste0("(mutant|mutated|wild[- ]?type)\\s+", g, "\\b"), question, ignore.case = TRUE, perl = TRUE)
  }, logical(1))]
  list(genes = setdiff(kept, in_condition), dropped = genes[is.na(hit)], in_condition = in_condition)
}

# Gene-like symbols in the request, used only when the model returns none.
# Cohort codes, probe IDs, ages and assay words are not genes.
askGeneTokens <- function(question) {
  tokens <- unique(unlist(strsplit(question, "[^A-Za-z0-9_.-]+", perl = TRUE), use.names = FALSE))
  tokens <- sub("[.]+$", "", tokens)
  human <- grepl("^[A-Z][A-Z0-9-]{1,14}$", tokens) & (grepl("[0-9]", tokens) | grepl("^[A-Z]{3,10}$", tokens))
  mouse <- grepl("^[A-Z][a-z][a-z0-9]{1,12}$", tokens) & grepl("[0-9]", tokens)
  stop_words <- c("RNA", "DNA", "MRNA", "TCGA", "HM450", "PCW", "ISH", "CNV", "SNP", "QPCR", "PCR", "UMAP",
                  "GTEX", "TPM", "FPKM", "CPM")
  keep <- tokens[(human | mouse) & !toupper(tokens) %in% c(stop_words, listStudies()$study) &
                   !grepl("^cg[0-9]{8}$|^[EP][0-9]+(\\.5)?$|^V[0-9]$", tokens)]
  keep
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
      cat("  ... ", nrow(x$options) - shown, " more in <this object>$options; you can also reply with the value.\n",
          sep = "")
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
  if (length(state$accepted)) {
    plan$slots$not_applied <- list(value = state$accepted, origin = "user",
                                   why = "no filter is available; the user chose to continue without it")
  }
  if (length(state$context)) {
    plan$slots$context <- list(value = state$context, origin = "user",
                               why = "recorded only; the choice card does not filter by it")
  }
  plan$plan_version <- askPlanVersion
  plan$id <- askPlanId(plan$task, plan$slots)
  plan$parent <- state$parent
  plan$model <- state$model
  plan$question <- state$question
  plan$planning <- if (isTRUE(state$local)) "local" else "network prechecks allowed"
  plan$notes <- unique(state$notes)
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

# Written conditions that this task cannot apply, one question each.
askConditions <- function(task, intent, org = "human") {
  other <- if (nzchar(intent$other_condition)) intent$other_condition
  found <- switch(task,
                  dev_expression = c(if (nzchar(intent$sample_type)) intent$sample_type,
                                     if (nzchar(intent$study)) intent$study,
                                     if (org == "mouse" && nzchar(intent$region)) intent$region, other),
                  meth_rna = c(if (nzchar(intent$region) && !grepl(intent$region, intent$study, fixed = TRUE)) {
                    intent$region
                  }, if (nzchar(intent$stage)) intent$stage, other),
                  character())
  found <- unique(found)
  # Keep the longer phrase when one condition contains another.
  found[!vapply(seq_along(found), function(k) {
    any(vapply(found[-k], function(other) grepl(found[k], other, fixed = TRUE), logical(1)))
  }, logical(1))]
}

askPendingCondition <- function(state) {
  pending <- setdiff(state$conditions, state$accepted)
  if (!length(pending)) return(NULL)
  state$pending_condition <- pending[1]
  reason <- switch(state$task,
                   dev_expression = if (identical(state$intent$org, "mouse") && identical(pending[1], state$intent$region)) {
                     "The mouse atlas plan has no region filter yet."
                   } else "Brain development plans filter by region and age only.",
                   meth_rna = "Methylation-RNA plans filter by cohort, probe and sample type only.",
                   "This plan has no filter for it.")
  options <- askOptions(c("Continue without this condition", "Stop here"),
                        c("recorded in the plan as not applied", "no plan is made"), list("continue", "stop"))
  askQuestion(paste0("'", pending[1], "' cannot be applied yet. ", reason, " Continue without it?"),
              options, "condition", state)
}

#' Ask a question and get a checked analysis plan
#'
#' Turn a Chinese or English request into a Genekitr plan with the local model
#' chosen by \code{setModel()}. The model only reads the request; Genekitr
#' checks genes, species, cohorts, region labels, ages, sample types and
#' probes against its data catalogs and asks one question when a choice would
#' change the result.
#' @param question The request, such as
#'   \code{"Where is TCF7L2 expressed in the fetal human brain?"}, or the
#'   answer to a question returned by an earlier call.
#' @param previous Optional earlier plan, result or question to refine or
#'   answer. Answers to a question are matched by number or by option text
#'   without using the model.
#' @param run Run the plan with \code{runPlan()} and return the result.
#' @param local Plan on this computer only: no precheck query is sent to a
#'   public data source. A methylation plan then needs the probe ID, or your
#'   permission to query the probe list. Set
#'   \code{options(genekitr.ask_local = TRUE)} to make this the default.
#' @return A plan to inspect, edit or run, a \code{gk_question} that needs an
#'   answer, or \code{NULL} when the request is out of scope, the user stops,
#'   or the model is unavailable. With \code{run = TRUE}, a \code{runPlan()}
#'   result.
#' @details The question, tables and conversation stay on this computer. The
#'   local model runs through Ollama at 127.0.0.1. Cohorts, BrainSpan region
#'   labels and ages are checked against catalogs bundled with Genekitr. Only
#'   the HM450 probe precheck for methylation plans queries cBioPortal,
#'   sending the gene symbol and cohort code; it is listed in
#'   \code{plan$prechecks} and skipped when \code{local = TRUE}. Running a
#'   plan queries the sources it names.
#'
#'   Genes and conditions are kept only when they are written in the request.
#'   Region, age and sample-type conditions enter the plan as slots,
#'   including exclusions such as "excluding metastatic samples". Ages can be
#'   periods (fetal, infancy, childhood, adolescence, adult), single ages or
#'   ranges ("16 pcw", "12 to 24 pcw", "P14"). A condition that has no filter,
#'   such as mutation status, sex or metastatic site, is raised as a
#'   question; continuing records it in the \code{not_applied} slot. Plans
#'   hide the question text when saved with \code{writePlan()}.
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
#' genAsk("CD274 cg02823866 methylation and RNA in SKCM metastases", local = TRUE)
#' }
#' @export
genAsk <- function(question, previous = NULL, run = FALSE, local = getOption("genekitr.ask_local", FALSE)) {
  if (!is.character(question) || length(question) != 1L || is.na(question) || !nzchar(trimws(question)) ||
      nchar(question) > 2000L) {
    stop("'question' must be one nonempty request of up to 2,000 characters.", call. = FALSE)
  }
  if (!isTRUE(local) && !isFALSE(local)) stop("'local' must be TRUE or FALSE.", call. = FALSE)
  question <- trimws(question)
  if (inherits(previous, "gk_result")) previous <- previous$plan
  out <- if (inherits(previous, "gk_question")) {
    askAnswer(question, previous)
  } else {
    if (!is.null(previous)) previous <- askAsPlan(previous)
    intent <- askIntent(question, previous)
    if (is.null(intent)) return(invisible(NULL))
    askResolve(intent, question, previous, local)
  }
  if (isTRUE(run) && inherits(out, "gk_plan")) return(runPlan(out))
  out
}

askAnswer <- function(answer, q) {
  state <- q$state
  if (identical(q$field, "genes")) {
    intent <- askIntent(paste(state$question, answer), NULL)
    if (is.null(intent)) return(invisible(NULL))
    return(askResolve(intent, paste(state$question, answer), NULL, isTRUE(state$local)))
  }
  if (q$field %in% c("probe", "probe_local") && grepl("^cg[0-9]{8}$", answer)) {
    if (q$field == "probe" && !answer %in% q$options$label) {
      message(answer, " is not one of the listed probes.")
      return(q)
    }
    state$intent$probe <- answer
    state$origin$probe <- "answer"
    return(askBuild(state))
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
  if (q$field == "condition") {
    if (identical(value, "stop")) {
      message("Stopped; no plan was made.")
      return(invisible(NULL))
    }
    state$accepted <- c(state$accepted, state$pending_condition)
    state$notes <- c(state$notes, paste0("Not applied: '", state$pending_condition, "'."))
  } else if (q$field == "probe_local") {
    state$local <- FALSE
    state$notes <- c(state$notes, "The probe list was queried with your permission.")
  } else if (q$field == "stage_filter") {
    state$intent$stage_filter <- if (is.null(value$stages)) FALSE else value
    state$origin$stage <- "answer"
  } else if (q$field == "sample_type") {
    state$intent$sample_type <- value
    state$intent$sample_exclude <- character()
    state$origin$sample_type <- "answer"
  } else {
    target <- if (identical(q$field, "genes_one")) "genes" else q$field
    state$intent[[target]] <- value
    state$origin[[target]] <- "answer"
  }
  askBuild(state)
}

# Keep model values only when written in the request, and fill values the model
# missed by scanning the request.
askGroundContext <- function(intent, question) {
  notes <- character()
  written <- function(value) nzchar(value) && grepl(value, question, fixed = TRUE)
  for (field in askTextFields) intent[[field]] <- askOr(intent[[field]], "")
  intent$change_probe <- isTRUE(intent$change_probe)
  for (field in askTextFields) {
    if (nzchar(intent[[field]]) && !written(intent[[field]])) {
      notes <- c(notes, paste0("Ignored ", field, " '", intent[[field]], "': not written in the request."))
      intent[[field]] <- ""
    }
  }
  found <- function(table) {
    key <- askMatchKey(question, table)
    if (nzchar(key)) regmatches(question, regexpr(key, question, ignore.case = TRUE)) else ""
  }
  # The longest synonym wins over a shorter model copy, e.g. hypothalamus over thalamus.
  region <- found(askSynonyms$region)
  if (!nzchar(intent$region) || (nzchar(region) && grepl(intent$region, region, fixed = TRUE))) intent$region <- region
  # "\u8111", "\u6210\u4eba\u5927\u8111" or "the human brain" name the whole brain, not a region.
  whole <- "^(\u4eba\u7c7b|\u4eba|\u6210\u4eba|\u6210\u5e74|\u80ce\u513f|\u5c0f\u9f20|\u9f20)?(\u7684)?(\u5168|\u6574\u4e2a)?(\u5927)?\u8111(\u90e8)?$|^(the )?((whole|entire|human|developing|adult|fetal|mouse) )*brains?$"
  if (nzchar(intent$region) && !nzchar(askMatchKey(intent$region, askSynonyms$region)) &&
      grepl(whole, intent$region, ignore.case = TRUE)) {
    intent$region <- ""
  }
  if (!nzchar(intent$study)) {
    # A written cohort code is more specific than a cancer name.
    codes <- regmatches(question, gregexpr("\\b(TCGA[-_ ]?)?[A-Z]{2,5}\\b", question, perl = TRUE))[[1]]
    codes <- codes[toupper(sub("^TCGA[-_ ]?", "", codes)) %in% listStudies()$study]
    intent$study <- if (length(codes)) codes[1] else found(askSynonyms$study)
  }
  stage <- askStagePhrase(question)
  if (!nzchar(intent$stage) || (nzchar(stage) && grepl(intent$stage, stage, fixed = TRUE))) intent$stage <- stage
  if (!nzchar(intent$probe)) {
    probe <- regmatches(question, regexpr("cg[0-9]{8}", question))
    if (length(probe)) intent$probe <- probe
  }
  stripped <- askStripRegions(question)
  if (nzchar(intent$sample_type) && !grepl(intent$sample_type, stripped, fixed = TRUE)) intent$sample_type <- ""
  if (!nzchar(intent$sample_type)) {
    key <- askMatchKey(stripped, askSynonyms$sample_type)
    if (nzchar(key)) intent$sample_type <- regmatches(stripped, regexpr(key, stripped, ignore.case = TRUE))
  }
  phrase <- askConditionPhrase(question)
  if (!nzchar(intent$other_condition) || (nzchar(phrase) && nchar(intent$other_condition) > 30L)) {
    intent$other_condition <- phrase
  }
  if (!intent$change_probe) {
    intent$change_probe <- grepl("\u6362\u4e00\u4e2a\u63a2\u9488|\u6362\u4e2a\u63a2\u9488|another probe|different probe", question, ignore.case = TRUE)
  }
  intent$notes <- notes
  intent
}

askResolve <- function(intent, question, previous, local = FALSE) {
  intent <- askGroundContext(intent, question)
  previous_genes <- if (!is.null(previous)) previous$slots$genes$value else character()
  read_genes <- character()
  if (!length(intent$genes) && intent$task %in% c("explore", "dev_expression", "meth_rna")) {
    read_genes <- askGeneTokens(question)
    intent$genes <- read_genes
  }
  grounded <- askGroundGenes(intent$genes, question, previous_genes)
  notes <- c(if (length(grounded$dropped)) {
    paste0("Ignored gene ", paste(grounded$dropped, collapse = ", "), ": not written in the request.")
  }, if (length(grounded$in_condition)) {
    paste0(paste(grounded$in_condition, collapse = ", "), " describes a condition, not a gene to query.")
  }, if (length(read_genes)) {
    paste0("Read gene ", paste(read_genes, collapse = ", "), " from the request; the model returned none.")
  }, intent$notes)
  task <- intent$task
  if (task == "refine" || (!is.null(previous) && task %in% c("clarify", previous$task) && !length(grounded$genes))) {
    if (is.null(previous)) task <- "clarify" else return(askRefine(intent, previous, notes, question, local))
  }
  if (task == "unsupported") {
    message("This request is outside what genAsk() can plan. Supported: next steps for a gene list, ",
            "brain development expression, and methylation-RNA correlation in TCGA cohorts.")
    return(invisible(NULL))
  }
  genes <- grounded$genes
  if (task == "clarify" || !length(genes)) {
    return(askQuestion("Which genes should I use? Write the gene symbols.", NULL, "genes",
                       list(question = question, notes = notes, local = local)))
  }
  org <- askInferOrg(genes, intent$organism)
  state <- list(task = task, question = question, notes = notes, model = intent$model, local = local,
                parent = if (!is.null(previous)) previous$id, accepted = character(),
                conditions = askConditions(task, intent, org$value),
                intent = askIntentState(intent, question, genes, org$value),
                origin = list(genes = "user", org = org$origin, org_why = org$why))
  if (task == "explore") {
    context <- unique(c(intent$region, intent$stage, intent$sample_type, intent$other_condition))
    state$context <- context[nzchar(context)]
    if (length(state$context)) {
      state$notes <- c(state$notes, paste0("Recorded '", paste(state$context, collapse = "', '"),
                                           "'. The choice card does not filter by it; choose an option, then refine."))
    }
  }
  if (task == "meth_rna" && nzchar(intent$probe)) state$origin$probe <- "user"
  askBuild(state)
}

# Resolved conditions carried in the planning state.
askIntentState <- function(intent, question, genes, org) {
  terms <- askSampleTerms(question)
  list(genes = genes, org = org, study = intent$study, region = intent$region,
       region_negated = askNegated(question, intent$region), stage = intent$stage,
       stage_negated = askNegated(question, intent$stage), probe = intent$probe,
       sample_text = intent$sample_type, sample_include = terms$type[!terms$negated],
       sample_exclude = terms$type[terms$negated], change_probe = FALSE)
}

askBuild <- function(state) {
  pending <- askPendingCondition(state)
  if (!is.null(pending)) return(pending)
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

# BrainSpan labels whose early prenatal samples were dissected more broadly.
askBroaderLabels <- c(
  "primary visual cortex (striate cortex, area V1/17)" = "occipital neocortex",
  "primary auditory cortex (core)" = "temporal neocortex",
  "inferolateral temporal cortex (area TEv, area 20)" = "temporal neocortex",
  "posterior (caudal) superior temporal cortex (area 22c)" = "temporal neocortex",
  "primary motor cortex (area M1, area 4)" = "primary motor-sensory cortex (samples)",
  "primary somatosensory cortex (area S1, areas 3,1,2)" = "primary motor-sensory cortex (samples)",
  "posteroventral (inferior) parietal cortex" = "parietal neocortex")

askStageSlot <- function(stage_filter, origin) {
  list(value = stage_filter$stages, origin = origin, text = stage_filter$text, why = stage_filter$why)
}

askBuildDev <- function(state) {
  i <- state$intent
  org <- i$org
  catalog <- if (org == "mouse") askMouseStages else unique(askBrainSpanCoverage()$stage)
  catalog <- catalog[order(askStageDays(catalog))]
  if (is.null(i$stage_filter) && nzchar(i$stage)) {
    resolved <- askResolveStage(i$stage, org, catalog, isTRUE(i$stage_negated))
    atlas <- if (org == "mouse") "Allen mouse" else "BrainSpan"
    if (is.null(resolved)) {
      return(askStageQuestion(org, catalog, state, paste0("I could not read the age condition '", i$stage, "' for the ",
                                                         atlas, " atlas. Which ages?")))
    }
    if (!length(resolved$stages)) {
      return(askStageQuestion(org, catalog, state, paste0("No ", atlas, " ages match '", i$stage, "' (available: ",
                                                         catalog[1], " to ", catalog[length(catalog)],
                                                         "). Which ages?")))
    }
    i$stage_filter <- resolved
    state$origin$stage <- askOr(state$origin$stage, "user")
  }
  stage_filter <- if (is.list(i$stage_filter)) i$stage_filter
  stage_origin <- askOr(state$origin$stage, "user")
  if (org == "mouse") {
    plan <- unclass(askTemplateDev(i$genes, "mouse", askOr(state$parent, "ask"), "dev", "user"))
    plan$slots$org$origin <- state$origin$org
    if (!is.null(stage_filter)) {
      plan$slots$stages <- askStageSlot(stage_filter, stage_origin)
      plan$steps <- c(plan$steps[1], list(list(id = "s1f", from = "s1",
                                               keep = list(list(column = "stage", op = "in", value = "{stages}")))),
                      plan$steps[-1])
      plan$steps[[3]]$from <- "s1f"
    }
    return(askFinish(plan, state))
  }
  coverage <- askBrainSpanCoverage()
  cov <- if (is.null(stage_filter)) coverage else coverage[coverage$stage %in% stage_filter$stages, , drop = FALSE]
  describe <- function(label) {
    d <- cov[cov$group == label, , drop = FALSE]
    if (!nrow(d)) return("no samples at the selected ages")
    d <- d[order(askStageDays(d$stage)), , drop = FALSE]
    paste0(d$stage[1], " to ", d$stage[nrow(d)], ", ", nrow(d), " stages, max donors ", max(d$donors))
  }
  tissue <- i$tissue
  exclude <- NULL
  if (is.null(tissue) && nzchar(i$region)) {
    labels <- unique(cov$group)
    pattern <- askTranslate(i$region, askSynonyms$region)
    matched <- labels[grepl(pattern, labels, ignore.case = TRUE)]
    state$intent <- i
    if (isTRUE(i$region_negated) && length(matched)) {
      exclude <- matched
    } else if (length(matched) == 1L) {
      broader <- unname(askBroaderLabels[matched])
      if (!is.na(broader) && broader %in% labels &&
          min(askStageDays(cov$stage[cov$group == broader])) < min(askStageDays(cov$stage[cov$group == matched]))) {
        options <- askOptions(c(paste("Only", matched), paste(matched, "+", broader)),
                              c(describe(matched), paste0(broader, ": ", describe(broader))),
                              list(matched, c(matched, broader)))
        return(askQuestion(paste0("Early samples are only labeled '", broader, "', which includes ", matched,
                                  ". Include them, shown as a separate label?"), options, "tissue", state))
      }
      tissue <- matched
      state$origin$tissue <- "user"
    } else {
      elsewhere <- setdiff(unique(coverage$group[grepl(pattern, coverage$group, ignore.case = TRUE)]), matched)
      candidates <- if (length(matched)) matched else labels
      details <- unname(vapply(candidates, describe, character(1)))
      values <- as.list(candidates)
      if (length(matched) > 1L) {
        candidates <- c(candidates, "All of these, shown separately")
        details <- c(details, "")
        values <- c(values, list(matched))
      }
      text <- if (length(matched)) {
        paste0("'", i$region, "' matches ", length(matched), " BrainSpan regions. Which one?")
      } else if (length(elsewhere)) {
        paste0("'", i$region, "' (", paste(elsewhere, collapse = "; "), ") has no BrainSpan samples at the ",
               "selected ages. Which region?")
      } else paste0("No BrainSpan region matches '", i$region, "'. Which region?")
      return(askQuestion(text, askOptions(candidates, details, values), "tissue", state))
    }
  }
  slots <- list(genes = list(value = i$genes, origin = "user"), org = list(value = "human", origin = state$origin$org))
  keep <- list()
  if (!is.null(tissue)) {
    slots$tissue <- list(value = tissue, origin = askOr(state$origin$tissue, "answer"),
                         text = if (nzchar(i$region)) i$region)
    keep <- c(keep, list(list(column = "group", op = "in", value = "{tissue}")))
  }
  if (!is.null(exclude)) {
    slots$exclude_tissue <- list(value = exclude, origin = "user", text = i$region)
    keep <- c(keep, list(list(column = "group", op = "not_in", value = "{exclude_tissue}")))
  }
  if (!is.null(stage_filter)) {
    if (identical(stage_filter$period, "prenatal")) {
      slots$stage_suffix <- list(value = "pcw", origin = stage_origin, text = stage_filter$text, why = stage_filter$why)
      keep <- c(keep, list(list(column = "stage", op = "ends_with", value = "{stage_suffix}")))
    } else {
      slots$stages <- askStageSlot(stage_filter, stage_origin)
      keep <- c(keep, list(list(column = "stage", op = "in", value = "{stages}")))
    }
  }
  steps <- list(list(id = "s1", call = "genExpr", args = list(id = "{genes}", atlas = "dev", org = "{org}",
                                                              output = "full")))
  if (length(keep)) steps <- c(steps, list(list(id = "s2", from = "s1", keep = keep)))
  plan <- list(task = "dev_expression",
               title = paste0(paste(i$genes, collapse = ", "), " in human brain development (BrainSpan)"),
               slots = slots, steps = steps, main = steps[[length(steps)]]$id)
  askFinish(plan, state)
}

askProbeOrder <- c("TSS200", "TSS1500", "5'UTR", "1stExon", "Body", "3'UTR")

askBuildMeth <- function(state) {
  i <- state$intent
  if (length(i$genes) != 1L) {
    options <- askOptions(i$genes, rep("", length(i$genes)), as.list(i$genes))
    return(askQuestion("Methylation and RNA are compared for one gene at a time. Which gene?", options,
                       "genes_one", state))
  }
  gene <- toupper(i$genes)
  # Cohort: bundled catalog
  if (is.null(i$study_code)) {
    catalog <- listStudies()
    # A cohort code written inside longer text, such as "SKCM metastases", is used directly.
    pattern <- "(?<![A-Za-z])(?:(?i)tcga[-_ ]?)?[A-Z]{2,5}(?![A-Za-z])"
    tokens <- regmatches(i$study, gregexpr(pattern, i$study, perl = TRUE))[[1]]
    tokens <- c(toupper(sub("^TCGA[-_ ]?", "", tokens, ignore.case = TRUE)),
                toupper(sub("^TCGA[-_ ]?", "", trimws(i$study), ignore.case = TRUE)))
    tokens <- unique(tokens[tokens %in% catalog$study])
    code <- if (length(tokens) == 1L) tokens else ""
    if (nzchar(code)) {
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
        state$intent <- i
        text <- if (nzchar(i$study)) paste0("'", i$study, "' matches ", nrow(hits), " TCGA cohorts. Which one?") else
          "Which TCGA cohort?"
        return(askQuestion(text, askOptions(paste(hits$study, hits$name), rep("", nrow(hits)), as.list(hits$study)),
                           "study_code", state))
      }
    }
  }
  # Probe list: the only network precheck, skipped in local planning
  probes <- NULL
  if (!isTRUE(state$local)) {
    message("Checking the probe list: sending ", gene, " and ", i$study_code,
            " to cBioPortal. Use genAsk(..., local = TRUE) to plan without it.")
    probes <- suppressMessages(genMut(gene, study = i$study_code, output = "probes"))
    state <- askRecordPrecheck(state, "genMut(output = 'probes')", paste0(gene, "; ", i$study_code))
  }
  types <- if (!is.null(probes)) unique(probes$sample_type) else askTcgaTypes
  type_detail <- function(t) {
    if (is.null(probes)) return("not checked in local planning")
    paste(max(probes$paired_n[probes$sample_type == t]), "paired samples")
  }
  sample_question <- function(text) {
    state$intent <- i
    askQuestion(text, askOptions(c(types, "All sample types, analyzed separately"),
                                 c(vapply(types, type_detail, ""), ""), c(as.list(types), list(""))),
                "sample_type", state)
  }
  # Sample type: written types must be recognized and present in the cohort
  if (is.null(i$sample_type)) {
    include <- i$sample_include
    if (nzchar(askOr(i$sample_text, "")) && !length(include) && !length(i$sample_exclude)) {
      return(sample_question(paste0("I could not match '", i$sample_text, "' to a TCGA sample type. Which samples?")))
    }
    if (length(include) > 1L) {
      return(sample_question(paste0("The request names ", paste(include, collapse = " and "),
                                    ". Which samples should the correlation use?")))
    }
    i$sample_type <- if (length(include)) include else ""
  }
  if (nzchar(i$sample_type) && !i$sample_type %in% types) {
    return(sample_question(paste0(i$study_code, " has no ", i$sample_type, " samples with ", gene,
                                  " data. Which samples?")))
  }
  exclude <- if (!nzchar(i$sample_type)) intersect(askOr(i$sample_exclude, character()), types) else character()
  absent <- setdiff(askOr(i$sample_exclude, character()), types)
  if (!nzchar(i$sample_type) && length(absent)) {
    state$notes <- c(state$notes, paste0(i$study_code, " has no ", paste(absent, collapse = ", "),
                                         " samples; nothing to exclude."))
  }
  remaining <- setdiff(types, exclude)
  if (length(exclude) && !length(remaining)) {
    return(sample_question(paste0("Excluding ", paste(exclude, collapse = ", "), " leaves no samples. Which samples?")))
  }
  # Probe
  ids <- character()
  if (!is.null(probes)) {
    ids <- unique(probes$probe)
    ids <- ids[order(match(probes$region[match(ids, probes$probe)], askProbeOrder, nomatch = 99L), ids)]
  }
  pair_text <- function(id) {
    d <- probes[probes$probe == id, , drop = FALSE]
    if (nzchar(i$sample_type)) d <- d[d$sample_type == i$sample_type, , drop = FALSE]
    if (length(exclude)) d <- d[!d$sample_type %in% exclude, , drop = FALSE]
    paste0(ifelse(is.na(d$region[1]), "unannotated", d$region[1]), "; paired ",
           paste(paste(d$sample_type, d$paired_n), collapse = ", "))
  }
  previous_probe <- i$previous_probe
  needs_probe <- !nzchar(i$probe) || isTRUE(i$change_probe) && identical(i$probe, previous_probe)
  if (nzchar(i$probe) && !needs_probe && !is.null(probes) && !(i$probe %in% ids)) {
    state$notes <- c(state$notes, paste0(i$probe, " is not an HM450 probe for ", gene, " in ", i$study_code, "."))
    needs_probe <- TRUE
  }
  if (needs_probe) {
    i$change_probe <- FALSE
    i$previous_probe <- NULL
    state$intent <- i
    if (is.null(probes)) {
      options <- askOptions(paste0("Query the probe list (sends ", gene, " and ", i$study_code, " to cBioPortal)"),
                            "", list("online"))
      return(askQuestion(paste0("Local planning cannot list ", gene, " probes. Reply with a probe ID such as ",
                                "cg02823866, or allow one probe-list query."), options, "probe_local", state))
    }
    choices <- setdiff(ids, previous_probe)
    if (!length(choices)) stop("No HM450 probes are available for ", gene, " in ", i$study_code, ".", call. = FALSE)
    text <- if (!is.null(previous_probe)) "Which probe instead?" else
      paste0(gene, " has ", length(choices), " HM450 probes in ", i$study_code, ", listed by position. Which probe?")
    return(askQuestion(text, askOptions(choices, unname(vapply(choices, pair_text, character(1))), as.list(choices)),
                       "probe", state))
  }
  if (is.null(probes)) {
    state$notes <- c(state$notes, paste0("Probe ", i$probe, " and the sample types were not prechecked (local ",
                                         "planning); runPlan() stops if the probe is not measured."))
  }
  slots <- list(genes = list(value = gene, origin = "user"),
                study = list(value = i$study_code, origin = askOr(state$origin$study, "answer"),
                             text = if (nzchar(i$study)) i$study),
                probe = list(value = i$probe, origin = askOr(state$origin$probe, "answer")))
  steps <- list(list(id = "s1", call = "genMut", args = list(id = "{genes}", study = "{study}", expr = "{genes}",
                                                            meth = "{probe}")))
  if (nzchar(i$sample_type)) {
    slots$sample_type <- list(value = i$sample_type, origin = askOr(state$origin$sample_type, "user"),
                              text = if (nzchar(askOr(i$sample_text, ""))) i$sample_text)
    steps <- c(steps, list(
      list(id = "s2", from = "s1", keep = list(list(column = "sample_type", op = "equals", value = "{sample_type}"))),
      list(id = "s3", call = "genCor", args = list(data = list(step = "s2"), x = "methylation_{probe}",
                                                   y = "expression_{genes}"))))
  } else if (length(exclude)) {
    slots$exclude_sample_type <- list(value = exclude, origin = "user",
                                      text = if (nzchar(askOr(i$sample_text, ""))) i$sample_text)
    steps <- c(steps, list(
      list(id = "s2", from = "s1",
           keep = list(list(column = "sample_type", op = "not_in", value = "{exclude_sample_type}"))),
      list(id = "s3", call = "genCor", seed = 247L,
           args = list(data = list(step = "s2"), x = "methylation_{probe}", y = "expression_{genes}",
                       by = "sample_type"),
           note = "Sample types differ in composition, so they are analyzed separately")))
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

askRefine <- function(intent, previous, notes, question, local) {
  value <- function(name) previous$slots[[name]]$value
  org <- askOr(value("org"), "human")
  state <- list(task = previous$task, question = question, notes = notes, model = intent$model, local = local,
                parent = previous$id, accepted = askOr(value("not_applied"), character()),
                origin = list(org = askOr(previous$slots$org$origin, "user")))
  fresh <- askIntentState(intent, question, value("genes"), org)
  if (previous$task %in% c("dev_expression", "dev_timeline")) {
    state$task <- "dev_expression"
    state$conditions <- askConditions("dev_expression", intent, org)
    state$intent <- fresh
    if (!nzchar(intent$stage)) {
      # Keep the earlier age filter unless the request changes it.
      if (!is.null(value("stage_suffix"))) {
        stages <- unique(askBrainSpanCoverage()$stage)
        state$intent$stage_filter <- list(stages = stages[endsWith(stages, "pcw")],
                                          text = previous$slots$stage_suffix$text,
                                          why = previous$slots$stage_suffix$why, period = "prenatal")
        state$origin$stage <- previous$slots$stage_suffix$origin
      } else if (!is.null(value("stages"))) {
        state$intent$stage_filter <- list(stages = value("stages"), text = previous$slots$stages$text,
                                          why = previous$slots$stages$why)
        state$origin$stage <- previous$slots$stages$origin
      }
    }
    if (!nzchar(intent$region) && !is.null(value("tissue"))) {
      state$intent$tissue <- value("tissue")
      state$origin$tissue <- previous$slots$tissue$origin
    }
    return(askBuild(state))
  }
  if (previous$task == "meth_rna") {
    state$conditions <- askConditions("meth_rna", intent)
    switch_probe <- intent$change_probe && !nzchar(intent$probe)
    state$intent <- fresh
    state$intent$study <- value("study")
    state$intent$study_code <- value("study")
    state$intent$probe <- if (nzchar(intent$probe)) intent$probe else value("probe")
    state$intent$change_probe <- switch_probe
    state$intent$previous_probe <- if (switch_probe) value("probe")
    if (!nzchar(intent$sample_type)) {
      # Keep the earlier sample selection unless the request changes it.
      state$intent$sample_type <- askOr(value("sample_type"), "")
      state$intent$sample_exclude <- askOr(value("exclude_sample_type"), character())
      state$intent$sample_text <- askOr(previous$slots$sample_type$text, "")
      state$origin$sample_type <- previous$slots$sample_type$origin
    }
    state$origin$study <- previous$slots$study$origin
    state$origin$probe <- if (nzchar(intent$probe)) "user" else previous$slots$probe$origin
    return(askBuild(state))
  }
  message("This plan cannot be refined in words yet. Use editPlan().")
  invisible(NULL)
}
