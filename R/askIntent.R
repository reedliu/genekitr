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
    message(askT("model_missing", askLang(question, askSessionLang())))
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
# Cell types: the brain atlases give region-level (tissue) expression only.
askCellTypePattern <- paste0(
  "\u5c11\u7a81\u80f6\u8d28\u524d\u4f53\u7ec6\u80de|\u5c11\u7a81\u80f6\u8d28\u7ec6\u80de|\u5c11\u7a81\u7ec6\u80de|\u661f\u5f62\u80f6\u8d28\u7ec6\u80de|\u5c0f\u80f6\u8d28\u7ec6\u80de|\u80f6\u8d28\u7ec6\u80de|\u5174\u594b\u6027\u795e\u7ecf\u5143|\u6291\u5236\u6027\u795e\u7ecf\u5143|\u4e2d\u95f4\u795e\u7ecf\u5143|\u795e\u7ecf\u5143|",
  "\u795e\u7ecf\u5e72\u7ec6\u80de|\u653e\u5c04\u72b6\u80f6\u8d28|\u5185\u76ae\u7ec6\u80de|\u5468\u7ec6\u80de|\u7ec6\u80de\u7c7b\u578b|\u5355\u7ec6\u80de|",
  "\\boligodendrocyte[a-z ]*(cells?)?|\\bOPCs?\\b|\\bastrocytes?|\\bmicroglia[a-z]*|\\b(excitatory |inhibitory )?(inter)?neurons?\\b|",
  "\\bglia(l cells?)?\\b|radial glia|endothelial cells?|\\bpericytes?|\\bcell[- ]types?\\b|single[- ]cell")

askConditionPattern <- paste0(
  askCellTypePattern, "|",
  "\u8111\u8f6c\u79fb|\u80ba\u8f6c\u79fb|\u809d\u8f6c\u79fb|\u9aa8\u8f6c\u79fb|\u6dcb\u5df4\u7ed3\u8f6c\u79fb|",
  "(brain|lung|liver|bone|lymph node) metasta[a-z]*|",
  "\u7a81\u53d8|\u91ce\u751f\u578b|\u7537\u6027|\u5973\u6027|\u5438\u70df|\u5316\u7597|\u514d\u75ab\u6cbb\u7597|\u6cbb\u7597|[IV]+\u671f|[\u4e00\u4e8c\u4e09\u56db]\u671f|",
  "\\bmutat[a-z]*|\\bmutant|wild[- ]?type|\\bmales?\\b|\\bfemales?\\b|\\bmen\\b|\\bwomen\\b|smok[a-z]*|",
  "\\btreated\\b|treatment|therapy|\\bstage [IV]+\\b")

askNegation <- paste0("excluding|exclude|except|without|other than|\\bnot\\b|\\bno\\b|leave out|leaving out|",
                      "\\bdrop(ping)?\\b|\\bomit(ting)?\\b|\\bremov(e|ing)\\b|apart from|aside from|don'?t|do not|never|",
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
  if (grepl(askNegation, trimws(prefix, "left"), ignore.case = TRUE, perl = TRUE)) return(TRUE)
  # A negation after the term, as in "\u4e18\u8111\u7684\u6837\u672c\u4e0d\u8981" or "\uff08P4 \u9664\u5916\uff09".
  suffix <- substr(question, pos + attr(pos, "match.length"), pos + attr(pos, "match.length") + 24L)
  grepl("^\\s*(\u7684)?(\u6837\u672c|\u7ec4\u7ec7|\u533a\u57df|\u90e8\u5206|\u6570\u636e|\u65f6\u671f|\u65f6\u95f4\u70b9)?\\s*(\u8bf7)?(\u4e0d\u8981|\u9664\u5916|\u53bb\u6389|\u53bb\u9664|\u6392\u9664|\u4e0d\u770b|\u4e0d\u7b97|\u4ee5\u5916|\u4e0d\u5305\u62ec)|^\\s*(samples?|regions?|ages?)?\\s*(are |is )?(excluded|removed|left out|aside|not included|not used)",
        suffix, ignore.case = TRUE, perl = TRUE)
}

# Cancer names for TCGA cohorts, in Chinese and common English, beyond the catalog names.
askCohortNames <- c(
  "\u80be\u4e0a\u817a\u76ae\u8d28\u764c" = "ACC", "\u8180\u80f1\u5c3f\u8def\u4e0a\u76ae\u764c" = "BLCA", "\u8180\u80f1\u764c" = "BLCA", "\u4e73\u817a\u6d78\u6da6\u764c" = "BRCA", "\u4e73\u817a\u764c" = "BRCA",
  "\u5bab\u9888\u764c" = "CESC", "\u80c6\u7ba1\u764c" = "CHOL", "\u7ed3\u80a0\u817a\u764c" = "COAD", "\u7ed3\u80a0\u764c" = "COAD", "\u5f25\u6f2b\u5927B\u7ec6\u80de\u6dcb\u5df4\u7624" = "DLBC",
  "\u98df\u7ba1\u764c" = "ESCA", "\u80f6\u8d28\u6bcd\u7ec6\u80de\u7624" = "GBM", "\u5934\u9888\u9cde\u764c" = "HNSC", "\u5934\u9888\u90e8\u9cde\u72b6\u7ec6\u80de\u764c" = "HNSC", "\u5934\u9888\u9cde\u72b6\u7ec6\u80de\u764c" = "HNSC",
  "\u5934\u9888\u764c" = "HNSC", "\u80be\u5acc\u8272\u7ec6\u80de\u764c" = "KICH", "\u80be\u900f\u660e\u7ec6\u80de\u764c" = "KIRC", "\u80be\u4e73\u5934\u72b6\u7ec6\u80de\u764c" = "KIRP", "\u80be\u4e73\u5934\u72b6\u764c" = "KIRP", "\u4e73\u5934\u72b6\u80be\u7ec6\u80de\u764c" = "KIRP", "\u900f\u660e\u7ec6\u80de\u80be\u7ec6\u80de\u764c" = "KIRC",
  "\u5acc\u8272\u7ec6\u80de\u80be\u7ec6\u80de\u764c" = "KICH",
  "\u6025\u6027\u9ad3\u7cfb\u767d\u8840\u75c5" = "LAML", "\u4f4e\u7ea7\u522b\u80f6\u8d28\u7624" = "LGG", "\u809d\u7ec6\u80de\u764c" = "LIHC", "\u809d\u764c" = "LIHC", "\u80ba\u817a\u764c" = "LUAD",
  "\u80ba\u9cde\u72b6\u7ec6\u80de\u764c" = "LUSC", "\u80ba\u9cde\u764c" = "LUSC", "\u95f4\u76ae\u7624" = "MESO", "\u5375\u5de2\u6d46\u6db2\u6027\u56ca\u817a\u764c" = "OV", "\u5375\u5de2\u764c" = "OV",
  "\u80f0\u817a\u5bfc\u7ba1\u817a\u764c" = "PAAD", "\u80f0\u817a\u764c" = "PAAD", "\u55dc\u94ec\u7ec6\u80de\u7624" = "PCPG", "\u526f\u795e\u7ecf\u8282\u7624" = "PCPG", "\u524d\u5217\u817a\u817a\u764c" = "PRAD",
  "\u524d\u5217\u817a\u764c" = "PRAD", "\u76f4\u80a0\u817a\u764c" = "READ", "\u76f4\u80a0\u764c" = "READ", "\u8089\u7624" = "SARC", "\u76ae\u80a4\u9ed1\u8272\u7d20\u7624" = "SKCM",
  "\u80c3\u817a\u764c" = "STAD", "\u80c3\u764c" = "STAD", "\u777e\u4e38\u751f\u6b96\u7ec6\u80de\u80bf\u7624" = "TGCT", "\u7532\u72b6\u817a\u4e73\u5934\u72b6\u764c" = "THCA", "\u7532\u72b6\u817a\u764c" = "THCA",
  "\u80f8\u817a\u7624" = "THYM", "\u5b50\u5bab\u5185\u819c\u764c" = "UCEC", "\u5b50\u5bab\u764c\u8089\u7624" = "UCS", "\u8461\u8404\u819c\u9ed1\u8272\u7d20\u7624" = "UVM", "\u773c\u90e8\u9ed1\u8272\u7d20\u7624" = "UVM",
  "prostate cancer" = "PRAD", "prostate adenocarcinoma" = "PRAD", "hepatocellular carcinoma" = "LIHC",
  "liver cancer" = "LIHC", "lung squamous cell carcinoma" = "LUSC", "lung adenocarcinoma" = "LUAD",
  "gastric cancer" = "STAD", "stomach adenocarcinoma" = "STAD", "stomach cancer" = "STAD",
  "clear cell renal cell carcinoma" = "KIRC", "kidney renal clear cell" = "KIRC", "papillary renal cell carcinoma" = "KIRP",
  "lower grade glioma" = "LGG", "low-grade glioma" = "LGG", "low grade glioma" = "LGG", "glioblastoma" = "GBM",
  "pancreatic cancer" = "PAAD", "pancreatic adenocarcinoma" = "PAAD", "ovarian cancer" = "OV",
  "endometrial cancer" = "UCEC", "endometrial carcinoma" = "UCEC", "thyroid cancer" = "THCA", "thyroid carcinoma" = "THCA",
  "bladder cancer" = "BLCA", "cervical cancer" = "CESC", "esophageal cancer" = "ESCA", "esophageal carcinoma" = "ESCA",
  "head and neck squamous cell carcinoma" = "HNSC", "head and neck cancer" = "HNSC", "cutaneous melanoma" = "SKCM",
  "skin cutaneous melanoma" = "SKCM", "uveal melanoma" = "UVM", "mesothelioma" = "MESO", "cholangiocarcinoma" = "CHOL")

# Cohorts named in a request by disease name; longer names are read first.
askNamedCohorts <- function(question) {
  studies <- listStudies()
  table <- c(stats::setNames(studies$study, tolower(studies$name)), askCohortNames)
  table <- table[order(-nchar(names(table)))]
  text <- tolower(question)
  codes <- character()
  for (name in names(table)) {
    if (grepl(name, text, fixed = TRUE)) {
      codes <- c(codes, table[[name]])
      text <- gsub(name, " ", text, fixed = TRUE)
    }
  }
  unique(codes[codes %in% studies$study])
}

# BrainSpan region names a request can write out: the label, the label without
# its bracketed notes, the Chinese name, common abbreviations and a few aliases.
askRegionAliases <- c(
  DFC = "dorsolateral prefrontal cortex", VFC = "ventrolateral prefrontal cortex",
  MFC = "anterior (rostral) cingulate (medial prefrontal) cortex", OFC = "orbital frontal cortex",
  M1C = "primary motor cortex (area M1, area 4)", S1C = "primary somatosensory cortex (area S1, areas 3,1,2)",
  IPC = "posteroventral (inferior) parietal cortex", A1C = "primary auditory cortex (core)",
  STC = "posterior (caudal) superior temporal cortex (area 22c)", ITC = "inferolateral temporal cortex (area TEv, area 20)",
  V1C = "primary visual cortex (striate cortex, area V1/17)", HIP = "hippocampus (hippocampal formation)",
  AMY = "amygdaloid complex", STR = "striatum", CBC = "cerebellar cortex", DTH = "dorsal thalamus",
  MGE = "medial ganglionic eminence", LGE = "lateral ganglionic eminence", CGE = "caudal ganglionic eminence",
  "medial prefrontal cortex" = "anterior (rostral) cingulate (medial prefrontal) cortex",
  "orbitofrontal cortex" = "orbital frontal cortex", "amygdala" = "amygdaloid complex",
  "mediodorsal thalamus" = "mediodorsal nucleus of thalamus", "mediodorsal nucleus of the thalamus" = "mediodorsal nucleus of thalamus",
  "mediodorsal nucleus" = "mediodorsal nucleus of thalamus",
  "\u5185\u4fa7\u524d\u989d\u53f6\u76ae\u5c42" = "anterior (rostral) cingulate (medial prefrontal) cortex", "\u7736\u989d\u53f6\u76ae\u5c42" = "orbital frontal cortex",
  "\u674f\u4ec1\u6838" = "amygdaloid complex", "\u6d77\u9a6c\u4f53" = "hippocampus (hippocampal formation)",
  "\u989e\u4e0a\u56de\u76ae\u5c42" = "posterior (caudal) superior temporal cortex (area 22c)", "\u989e\u4e0a\u56de" = "posterior (caudal) superior temporal cortex (area 22c)",
  "\u989e\u4e0b\u56de\u76ae\u5c42" = "inferolateral temporal cortex (area TEv, area 20)", "\u989e\u4e0b\u56de" = "inferolateral temporal cortex (area TEv, area 20)",
  "\u8fd0\u52a8\u76ae\u5c42" = "primary motor cortex (area M1, area 4)", "\u4f53\u611f\u76ae\u5c42" = "primary somatosensory cortex (area S1, areas 3,1,2)",
  "\u542c\u89c9\u76ae\u5c42" = "primary auditory cortex (core)", "\u89c6\u89c9\u76ae\u5c42" = "primary visual cortex (striate cortex, area V1/17)",
  "\u4e0b\u9876\u53f6\u76ae\u5c42" = "posteroventral (inferior) parietal cortex", "\u524d\u6263\u5e26\u56de" = "anterior (rostral) cingulate (medial prefrontal) cortex",
  "superior temporal cortex" = "posterior (caudal) superior temporal cortex (area 22c)",
  "superior temporal gyrus" = "posterior (caudal) superior temporal cortex (area 22c)",
  "inferior temporal cortex" = "inferolateral temporal cortex (area TEv, area 20)",
  "inferior temporal gyrus" = "inferolateral temporal cortex (area TEv, area 20)",
  "motor cortex" = "primary motor cortex (area M1, area 4)", "somatosensory cortex" = "primary somatosensory cortex (area S1, areas 3,1,2)",
  "auditory cortex" = "primary auditory cortex (core)", "visual cortex" = "primary visual cortex (striate cortex, area V1/17)",
  "inferior parietal cortex" = "posteroventral (inferior) parietal cortex",
  "anterior cingulate cortex" = "anterior (rostral) cingulate (medial prefrontal) cortex")

askRegionNames <- function() {
  labels <- unique(askBrainSpanCoverage()$group)
  zh <- unname(askRegionZh[labels])
  names <- data.frame(label = rep(labels, 4L),
                      name = c(labels, trimws(gsub("\\s*\\([^)]*\\)", "", labels)), zh, trimws(gsub("\uff08[^\uff09]*\uff09", "", zh))),
                      abbreviation = FALSE, stringsAsFactors = FALSE)
  aliases <- askRegionAliases[askRegionAliases %in% labels]
  names <- rbind(names, data.frame(label = unname(aliases), name = names(aliases),
                                   abbreviation = grepl("^[A-Z0-9]{3}$", names(aliases)), stringsAsFactors = FALSE))
  names <- names[!is.na(names$name) & nchar(names$name) >= 2L, , drop = FALSE]
  names[!duplicated(names$name), , drop = FALSE]
}

# Shared endings, such as "medial or caudal ganglionic eminence" or "\u80cc\u5916\u4fa7\u548c\u8179\u5916\u4fa7\u524d\u989d\u53f6\u76ae\u5c42".
askRegionEllipsis <- function(names) {
  full <- names[!names$abbreviation, , drop = FALSE]
  out <- list()
  english <- full[grepl("^[a-z]+ [a-z ]+$", full$name), , drop = FALSE]
  tails <- sub("^[a-z]+ ", "", english$name)
  for (tail in unique(tails[duplicated(tails)])) {
    rows <- english[tails == tail, , drop = FALSE]
    out[[length(out) + 1L]] <- list(tail = tail, heads = sub(" .*$", "", rows$name), labels = rows$label,
                                    joiner = "\\s*(?:,|/|and|or|versus|vs\\.?)\\s*", space = "\\s+")
  }
  chinese <- full[grepl("^[\u4e00-\u9fff]+$", full$name), , drop = FALSE]
  for (tail in c("\u795e\u7ecf\u8282\u9686\u8d77", "\u524d\u989d\u53f6\u76ae\u5c42")) {
    rows <- chinese[endsWith(chinese$name, tail) & nchar(chinese$name) > nchar(tail), , drop = FALSE]
    if (nrow(rows) < 2L) next
    out[[length(out) + 1L]] <- list(tail = tail, heads = substr(rows$name, 1L, nchar(rows$name) - nchar(tail)),
                                    labels = rows$label, joiner = "\\s*(?:\u3001|\uff0c|,|\u548c|\u4e0e|\u53ca|\u6216|\u4ee5\u53ca|\u8ddf)\\s*", space = "\\s*")
  }
  out
}

# Regions written out in a request, with whether each one is excluded.
askRegionMentions <- function(question) {
  empty <- data.frame(label = character(), text = character(), negated = logical(), stringsAsFactors = FALSE)
  names <- tryCatch(askRegionNames(), error = function(e) NULL)
  if (is.null(names)) return(empty)
  masked <- question
  found <- empty
  blank <- function(hit) strrep(" ", nchar(hit))
  for (e in askRegionEllipsis(names)) {
    heads <- paste(e$heads, collapse = "|")
    pattern <- paste0("(?<![A-Za-z])(?:", heads, ")(?:", e$joiner, "(?:", heads, "))+", e$space, e$tail)
    m <- gregexpr(pattern, masked, perl = TRUE, ignore.case = TRUE)
    hits <- regmatches(masked, m)[[1]]
    for (hit in hits) {
      words <- regmatches(hit, gregexpr(heads, hit, perl = TRUE, ignore.case = TRUE))[[1]]
      labels <- e$labels[match(tolower(words), tolower(e$heads))]
      found <- rbind(found, data.frame(label = labels, text = hit, negated = askNegated(question, hit),
                                       stringsAsFactors = FALSE))
    }
    if (length(hits)) regmatches(masked, m) <- list(vapply(hits, blank, ""))
  }
  names <- names[order(-nchar(names$name)), , drop = FALSE]
  for (k in seq_len(nrow(names))) {
    name <- names$name[k]
    quoted <- gsub("([][(){}.*+?^$|\\\\])", "\\\\\\1", name)
    pattern <- if (names$abbreviation[k]) paste0("(?<![A-Za-z0-9])", quoted, "(?![A-Za-z0-9])") else
      if (grepl("^[A-Za-z]", name)) paste0("(?<![A-Za-z])", quoted, "(?![A-Za-z])") else quoted
    m <- gregexpr(pattern, masked, perl = TRUE, ignore.case = !names$abbreviation[k])
    hits <- regmatches(masked, m)[[1]]
    if (!length(hits)) next
    found <- rbind(found, data.frame(label = names$label[k], text = hits[1], negated = askNegated(question, hits[1]),
                                     stringsAsFactors = FALSE))
    regmatches(masked, m) <- list(vapply(hits, blank, ""))
  }
  found <- found[!duplicated(found$label), , drop = FALSE]
  if (nrow(found) > 1L) {
    # "except A and B": the exclusion covers every region in the list.
    at <- vapply(found$text, function(t) regexpr(t, question, fixed = TRUE)[1], integer(1))
    found <- found[order(at), , drop = FALSE]
    at <- sort(at)
    for (k in seq_len(nrow(found))[-1]) {
      gap <- substr(question, at[k - 1L] + nchar(found$text[k - 1L]), at[k] - 1L)
      if (found$negated[k - 1L] && !found$negated[k] &&
          grepl("^\\s*(,|\uff0c|\u3001|\u548c|\u4e0e|\u53ca|\u4ee5\u53ca|or|and|nor)?\\s*(the\\s+)?$", gap, ignore.case = TRUE, perl = TRUE)) {
        found$negated[k] <- TRUE
      }
    }
  }
  found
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
    prenatal = list(words = "\u80ce\u513f|\u4ea7\u524d|\u80da\u80ce|fetal|fetus|prenatal|embryo", label = "Prenatal (8 to 37 pcw)", label_zh = "\u4ea7\u524d\uff088\u201337 pcw\uff09",
                    keep = function(s) endsWith(s, "pcw"), why = "BrainSpan prenatal ages (post-conception weeks)"),
    postnatal = list(words = "\u51fa\u751f\u540e|\u4ea7\u540e|\u751f\u540e|postnatal|after birth", label = "Postnatal (4 mos to 40 yrs)", label_zh = "\u51fa\u751f\u540e\uff084 \u4e2a\u6708\u201340 \u5c81\uff09",
                     keep = function(s) !endsWith(s, "pcw"), why = "all BrainSpan ages after birth"),
    infancy = list(words = "\u5a74\u513f|infan", label = "Infancy (birth to < 1 yr)", label_zh = "\u5a74\u513f\u671f\uff08\u51fa\u751f\u81f3 1 \u5c81\u524d\uff09",
                   keep = function(s) endsWith(s, "mos"), why = "Kang et al. 2011 period: birth to 1 year"),
    childhood = list(words = "\u513f\u7ae5|\u7ae5\u5e74|child", label = "Childhood (1 to 11 yrs)", label_zh = "\u513f\u7ae5\u671f\uff081\u201311 \u5c81\uff09",
                     keep = function(s) endsWith(s, "yrs") & askStageDays(s) < askStageDays("12 yrs"),
                     why = "Kang et al. 2011 periods: 1 to 11 years"),
    adolescence = list(words = "\u9752\u5c11\u5e74|\u9752\u6625\u671f|adolescen", label = "Adolescence (12 to 19 yrs)", label_zh = "\u9752\u6625\u671f\uff0812\u201319 \u5c81\uff09",
                       keep = function(s) endsWith(s, "yrs") & askStageDays(s) >= askStageDays("12 yrs") &
                         askStageDays(s) < askStageDays("20 yrs"),
                       why = "Kang et al. 2011 period: 12 to 19 years"),
    adulthood = list(words = "\u6210\u4eba|\u6210\u5e74|adult", label = "Adulthood (20 to 40 yrs)", label_zh = "\u6210\u5e74\u671f\uff0820\u201340 \u5c81\uff09",
                     keep = function(s) endsWith(s, "yrs") & askStageDays(s) >= askStageDays("20 yrs"),
                     why = "Kang et al. 2011 periods: 20 years and older")),
  mouse = list(
    prenatal = list(words = "\u80ce\u513f|\u4ea7\u524d|\u80da\u80ce|\u80da\u671f|embryo|prenatal|fetal", label = "Embryonic (E11.5 to E18.5)", label_zh = "\u80da\u80ce\u671f\uff08E11.5\u2013E18.5\uff09",
                    keep = function(s) startsWith(s, "E"), why = "Allen embryonic ages"),
    postnatal = list(words = "\u51fa\u751f\u540e|\u4ea7\u540e|\u751f\u540e|postnatal|after birth", label = "Postnatal (P4 to P56)", label_zh = "\u51fa\u751f\u540e\uff08P4\u2013P56\uff09",
                     keep = function(s) startsWith(s, "P"), why = "Allen postnatal ages"),
    adulthood = list(words = "\u6210\u5e74|\u6210\u9f20|adult", label = "Adult (P56)", label_zh = "\u6210\u5e74\uff08P56\uff09", keep = function(s) s == "P56",
                     why = "the Allen Developing Mouse Brain Atlas uses P56 as its adult age")))

askHumanUnit <- "(pcw|weeks?|wks?|months?|mos?|yrs?|years?)(?![A-Za-z])|\u5468|\u4e2a\u6708|\u6708\u9f84|\u5c81"
askStageNumber <- paste0("(?<![A-Za-z0-9.])[0-9]+(\\.[0-9]+)?\\s*(", askHumanUnit, ")?",
                         "\\s*(\u5230|\u81f3|-|~|to)\\s*[0-9]+(\\.[0-9]+)?\\s*(", askHumanUnit, ")|",
                         "(?<![A-Za-z0-9.])[0-9]+(\\.[0-9]+)?\\s*(", askHumanUnit, ")")
askStageBound <- "\u53ca\u4ee5\u540e|\u53ca\u4e4b\u540e|\u53ca\u4ee5\u524d|\u53ca\u4e4b\u524d|\u6216\u4ee5\u540e|\u4ee5\u4e0a|\u4ee5\u4e0b|\u4e4b\u540e|\u4e4b\u524d|\u4ee5\u540e|\u4ee5\u524d|\u8d77|\u5f00\u59cb|or older|or younger|and older|and above|and younger|onwards?|and later|or later|and up"
askStagePrefix <- "(over|above|after|before|under|below|older than|younger than|at least|at most|up to|until|through|no later than)\\s+"

# "All ages" in a request: no age filter, and an earlier one is dropped.
askAllAges <- function(question) {
  grepl(paste0("(\u6240\u6709|\u5168\u90e8|\u5404\u4e2a?|\u6bcf\u4e2a|\u6574\u4e2a)(\u7684)?(\u5e74\u9f84|\u65f6\u671f|\u9636\u6bb5|\u53d1\u80b2\u65f6\u671f|\u53d1\u80b2\u9636\u6bb5|\u5e74\u9f84\u6bb5|\u65f6\u95f4\u70b9)|\u5168(\u5e74\u9f84|\u65f6\u671f|\u53d1\u80b2\u671f)|",
               "\\ball (ages|stages|periods|time ?points|developmental stages)\\b|\\bevery (age|stage)\\b|",
               "\\bacross (all )?(ages|stages|development|the lifespan)\\b|\\bwhole lifespan\\b"),
        question, ignore.case = TRUE, perl = TRUE)
}

# The stage words in a request, such as "fetal", "12 pcw" or "after P14".
# "16 and 17 pcw", "12\u300116 \u548c 17 pcw": a listed number without a unit takes the unit after the list.
askSpellListed <- function(question) {
  listed <- paste0("(?<![A-Za-z0-9.])([0-9]+(?:\\.[0-9]+)?)(\\s*(?:,|\uff0c|\u3001|\\band\\b|\\bor\\b|\u548c|\u53ca|\u4e0e|\u6216)\\s*)",
                   "([0-9]+(?:\\.[0-9]+)?)\\s*(", askHumanUnit, ")")
  repeat {
    spelled <- gsub(listed, "\\1 \\4\\2\\3 \\4", question, ignore.case = TRUE, perl = TRUE)
    if (identical(spelled, question)) return(question)
    question <- spelled
  }
}

askStagePhrase <- function(question) {
  # "36- to 40-year-olds" reads as "36 to 40 years".
  question <- gsub("([0-9])\\s*-\\s*(to|and)\\s+", "\\1 \\2 ", question, ignore.case = TRUE, perl = TRUE)
  question <- gsub("[- ]?years?[- ]olds?", " years", question, ignore.case = TRUE, perl = TRUE)
  question <- askSpellListed(question)
  # "16 and 17 pcw", "12\u300116 \u548c 17 pcw": a listed number without a unit takes the unit after the list.
  unit_number <- paste0("[0-9]+(\\.[0-9]+)?\\s*(", askHumanUnit, ")")
  number <- paste0("(", askStagePrefix, ")?(", askStageNumber, ")\\s*(", askStageBound, ")?")
  mouse <- paste0("(", askStagePrefix, ")?\\b[EP][0-9]+(\\.5)?\\b\\s*(", askStageBound, ")?")
  words <- paste(unique(c(vapply(askPeriods$human, `[[`, "", "words"), vapply(askPeriods$mouse, `[[`, "", "words"))),
                 collapse = "|")
  patterns <- c(
    # "from birth to 5 years" / "\u4ece\u51fa\u751f\u540e\u5230 5 \u5c81"
    paste0("(\u4ece)?(\u51fa\u751f\u540e?|birth)\\s*(\u5230|\u81f3|-|~|to|until|through)\\s*", unit_number, "(\\s*(\u4e4b\u524d|\u4ee5\u524d))?"),
    paste0("between\\s+", unit_number, "\\s+and\\s+", unit_number),
    paste0("between\\s+[EP][0-9]+(\\.5)?\\s+and\\s+[EP][0-9]+(\\.5)?"),
    # "E13.5 \u5230 P14", "E11.5-P4", "from E15.5 to P14"
    "\\b[EP][0-9]+(\\.5)?\\s*(\u5230|\u81f3|-|~|to|through|until)\\s*[EP][0-9]+(\\.5)?\\b",
    number, mouse, words)
  masked <- question
  hits <- data.frame(text = character(), start = integer(), end = integer(), rank = integer())
  for (k in seq_along(patterns)) {
    m <- gregexpr(patterns[k], masked, ignore.case = TRUE, perl = TRUE)
    found <- regmatches(masked, m)[[1]]
    if (!length(found)) next
    hits <- rbind(hits, data.frame(text = trimws(found), start = as.integer(m[[1]]),
                                   end = as.integer(m[[1]]) + nchar(found) - 1L, rank = k))
    regmatches(masked, m) <- list(strrep(" ", nchar(found)))
  }
  if (!nrow(hits)) return("")
  # The most specific phrase is read; other ages join it only when linked by a
  # conjunction, as in "P4 and in the adult", not "\u6210\u4eba\u5927\u8111 16 pcw". Excluded ages,
  # as in "\u51fa\u751f\u540e\uff08P4 \u9664\u5916\uff09", are subtracted.
  hits <- hits[order(hits$start), , drop = FALSE]
  negated <- vapply(hits$text, function(h) askNegated(question, h), logical(1))
  # "apart from P28 and P56": the exclusion covers every age in the list.
  for (k in seq_len(nrow(hits))[-1]) {
    gap <- substr(question, hits$end[k - 1L] + 1L, hits$start[k] - 1L)
    if (negated[k - 1L] && !negated[k] && grepl("^\\s*(,|\uff0c|\u3001|\u548c|\u4e0e|\u53ca|or|and|nor)\\s*$", gap, ignore.case = TRUE, perl = TRUE)) {
      negated[k] <- TRUE
    }
  }
  if (all(negated)) return(paste0("- ", paste(unique(hits$text), collapse = " - ")))
  positive <- which(!negated)
  keep <- positive[order(hits$rank[positive], hits$start[positive])][1]
  linked <- function(a, b) {
    gap <- substr(question, min(hits$end[c(a, b)]) + 1L, max(hits$start[c(a, b)]) - 1L)
    nchar(gap) <= 25L && grepl("\\band\\b|\\bor\\b|as well as|plus|\u548c|\u53ca|\u4e0e|\u4ee5\u53ca|\u8ddf|\u6216|\u3001|,|\uff0c|/", gap, ignore.case = TRUE, perl = TRUE)
  }
  repeat {
    more <- setdiff(positive[vapply(positive, function(b) any(vapply(keep, linked, logical(1), b = b)), logical(1))], keep)
    if (!length(more)) break
    keep <- c(keep, more)
  }
  out <- paste(unique(hits$text[sort(keep)]), collapse = " + ")
  # A period word right after an age, as in "25 pcw \u53ca\u4ee5\u540e\u7684\u80ce\u513f\u671f", narrows it.
  narrow <- setdiff(positive[hits$rank[positive] == length(patterns)], keep)
  for (b in narrow) {
    gap <- substr(question, max(hits$end[keep][hits$end[keep] < hits$start[b]], 0L) + 1L, hits$start[b] - 1L)
    if (any(hits$end[keep] < hits$start[b]) && nchar(gap) <= 4L && grepl("^\\s*(\u7684|of the|in the)?\\s*$", gap)) {
      out <- paste(out, "&", hits$text[b])
    }
  }
  if (any(negated)) out <- paste(c(out, unique(hits$text[negated])), collapse = " - ")
  out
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
  if (grepl(" & ", text, fixed = TRUE)) {
    parts <- lapply(strsplit(text, " & ", fixed = TRUE)[[1]], askResolveStage, org = org, stages = stages)
    if (any(vapply(parts, is.null, logical(1)))) return(NULL)
    both <- Reduce(intersect, lapply(parts, `[[`, "stages"))
    return(list(stages = stages[stages %in% both], text = text,
                why = paste(vapply(parts, `[[`, "", "why"), collapse = " within ")))
  }
  minus <- strsplit(text, " - ", fixed = TRUE)[[1]]
  if (length(minus) > 1L || startsWith(text, "- ")) {
    all_negated <- startsWith(text, "- ")
    first <- if (all_negated) list(stages = stages, why = "all ages") else askResolveStage(trimws(minus[1]), org, stages)
    removed <- lapply(trimws(sub("^- ", "", if (all_negated) minus else minus[-1])), askResolveStage,
                      org = org, stages = stages)
    if (is.null(first) || any(vapply(removed, is.null, logical(1)))) return(NULL)
    gone <- unique(unlist(lapply(removed, `[[`, "stages")))
    return(list(stages = setdiff(first$stages, gone), text = text, why = paste(first$why, "minus the excluded ages")))
  }
  parts <- strsplit(text, " + ", fixed = TRUE)[[1]]
  if (length(parts) > 1L) {
    each <- lapply(parts, askResolveStage, org = org, stages = stages)
    if (any(vapply(each, is.null, logical(1)))) return(NULL)
    kept <- unique(unlist(lapply(each, `[[`, "stages")))
    out <- list(stages = stages[stages %in% kept], text = text,
                why = paste(unique(vapply(each, `[[`, "", "why")), collapse = "; "))
    if (negated) out <- list(stages = setdiff(stages, out$stages), text = text, why = paste("all ages except", out$why))
    return(out)
  }
  values <- askStageValues(text, org)
  # "From birth to 5 years" starts at birth.
  if (length(values) == 1L && org == "human" && grepl("(\u51fa\u751f\u540e?|birth)\\s*(\u5230|\u81f3|-|~|to|until|through)", text, ignore.case = TRUE)) {
    values <- c(280, values)
  }
  days <- askStageDays(stages)
  out <- NULL
  if (length(values)) {
    lo <- min(values)
    hi <- max(values)
    # "\u5230 2 \u5c81\u4e4b\u524d": the end of the range is left out.
    if (length(values) > 1L && grepl("(\u4e4b\u524d|\u4ee5\u524d)\\s*$", text)) hi <- hi - 1
    if (length(values) == 1L) {
      if (grepl("\u4ee5\u4e0a|\u4e4b\u540e|\u4ee5\u540e|\u8d77|\u5f00\u59cb|older|after|over|above|at least|onward|later|and up", text, ignore.case = TRUE)) hi <- Inf
      if (grepl("\u4ee5\u4e0b|\u4e4b\u524d|\u4ee5\u524d|younger|before|under|below|at most|up to|until|through|no later than", text, ignore.case = TRUE)) lo <- -Inf
      # "After E15.5" and "older than" leave out the written age itself.
      if (grepl("\u4e4b\u540e|(?<!or )later than|older than|\\bafter\\b", text, ignore.case = TRUE, perl = TRUE) &&
          !grepl("\u53ca\u4e4b\u540e|\u53ca\u4ee5\u540e|\u6216\u4e4b\u540e|or later|and later|onward", text, ignore.case = TRUE)) lo <- lo + 1
      # "Before 20 pcw" and "younger than" leave out the written age itself.
      if (grepl("\u4e4b\u524d|\u4ee5\u524d|younger than|before|under|below", text, ignore.case = TRUE)) hi <- hi - 1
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
  lang <- askOr(state$lang, "en")
  labels <- c(unname(vapply(periods, `[[`, "", if (lang == "zh") "label_zh" else "label")), askT("all_ages", lang))
  details <- vapply(values, function(v) if (is.null(v$stages)) "" else askT("n_ages", lang, length(v$stages)), "")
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
  lang <- askOr(x$state$lang, "en")
  session <- askSessionOn() && identical(askSession$current, x)
  cat(x$text, "\n", sep = "")
  if (NROW(x$options)) {
    shown <- if (nrow(x$options) > 15L) 12L else nrow(x$options)
    for (i in seq_len(shown)) {
      cat(sprintf("  %d. %s%s\n", x$options$choice[i], x$options$label[i],
                  if (nzchar(x$options$detail[i])) paste0("  (", x$options$detail[i], ")") else ""))
    }
    if (shown < nrow(x$options)) {
      cat("  ", askT("more_options", lang, nrow(x$options) - shown), "\n", sep = "")
    }
    cat(askT(if (session) "reply_pick" else "reply_pick_prev", lang), "\n", sep = "")
  } else {
    cat(askT(if (session) "reply_free" else "reply_free_prev", lang), "\n", sep = "")
  }
  if (length(x$state$notes)) cat(paste0(askT("note", lang), x$state$notes, "\n"), sep = "")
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
  # In brain plans an age or region phrase is handled by the age and region filters.
  if (!is.null(other) && task == "dev_expression" &&
      (nzchar(askStagePhrase(other)) || NROW(askRegionMentions(other)) > 0L)) {
    other <- NULL
  }
  # A sample type ("\u53bb\u6389\u764c\u65c1\u6b63\u5e38\u7ec4\u7ec7") is a supported filter, unless it names a metastasis site.
  if (!is.null(other) && task == "meth_rna" && nzchar(askMatchKey(askStripRegions(other), askSynonyms$sample_type)) &&
      !grepl("\u8111\u8f6c\u79fb|\u80ba\u8f6c\u79fb|\u809d\u8f6c\u79fb|\u9aa8\u8f6c\u79fb|\u6dcb\u5df4\u7ed3\u8f6c\u79fb|(brain|lung|liver|bone|lymph node) metasta", other, ignore.case = TRUE)) {
    other <- NULL
  }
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
  lang <- askOr(state$lang, "en")
  condition <- pending[1]
  site <- grepl("\u8111\u8f6c\u79fb|\u80ba\u8f6c\u79fb|\u809d\u8f6c\u79fb|\u9aa8\u8f6c\u79fb|\u6dcb\u5df4\u7ed3\u8f6c\u79fb|(brain|lung|liver|bone|lymph node) metasta", condition, ignore.case = TRUE)
  cell <- grepl(askCellTypePattern, condition, ignore.case = TRUE, perl = TRUE)
  key <- if (cell && state$task == "dev_expression") {
    "reason_celltype"
  } else if (state$task == "dev_expression" && identical(state$intent$org, "mouse") &&
             identical(condition, state$intent$region)) {
    "reason_mouse_region"
  } else if (state$task == "dev_expression") {
    "reason_dev"
  } else if (state$task == "meth_rna" && site) {
    "reason_site"
  } else if (state$task == "meth_rna" && grepl("\u7a81\u53d8|\u91ce\u751f\u578b|mutat|mutant|wild", condition, ignore.case = TRUE)) {
    "reason_mut"
  } else if (state$task == "meth_rna" &&
             grepl("\u7537|\u5973|\u5c81|\u5e74\u9f84|\u671f|\u7ea7|\u6cbb\u7597|\u5316\u7597|\u5438\u70df|\\bmales?\\b|females?|\\bmen\\b|women|\\bage|stage|grade|treat|therap|smok|\\bover [0-9]+|older than|younger than|under [0-9]+",
                   condition, ignore.case = TRUE)) {
    "reason_clin"
  } else if (state$task == "meth_rna") "reason_meth" else "reason_other"
  if (key %in% c("reason_mut", "reason_clin")) key <- c(key, "reason_meth")
  reason <- paste(vapply(key, function(k) askT(k, lang), ""), collapse = if (lang == "zh") "" else " ")
  continue <- if (site && identical(state$intent$sample_include, "Metastatic")) "cond_continue_site" else
    if (cell && state$task == "dev_expression") "cond_continue_cell" else "cond_continue"
  options <- askOptions(c(askT(continue, lang), askT("cond_stop", lang)),
                        c(askT("cond_continue_d", lang), askT("cond_stop_d", lang)), list("continue", "stop"))
  askQuestion(askT("cond_q", lang, condition, reason), options, "condition", state)
}

#' Ask Genekitr in plain language
#'
#' The single entry point for everyday use: ask a question in Chinese or
#' English, and \code{genAsk()} finds the data, runs the analysis and answers
#' with the result, its source, the denominators and what you can do next.
#' Reply with \code{genAsk()} again to pick a next step, answer a question,
#' change a condition, save the project or continue a saved one.
#' @param question A request such as
#'   \code{"Where is TCF7L2 expressed in the human brain at 12 pcw?"}, a reply
#'   such as \code{"1"}, \code{"do the first one"} or \code{"only switch the
#'   probe"}, or a project command: \code{"save"} (optionally
#'   \code{"save as <name>"}), \code{"continue where I left off"} or
#'   \code{"list projects"}. Chinese works the same way.
#' @param previous The result, plan or question to continue. By default
#'   \code{genAsk()} continues the current project of this R session; pass
#'   \code{NULL} to start fresh.
#' @param run Run the analysis when the question is clear. Use
#'   \code{run = FALSE} to preview the plan. Defaults to
#'   \code{getOption("genekitr.ask_run", TRUE)}.
#' @param local Plan on this computer only: no precheck query is sent to a
#'   public data source, and plans are not run until you reply "run". A
#'   methylation plan then needs the probe ID, or your permission to query the
#'   probe list. Defaults to \code{getOption("genekitr.ask_local", FALSE)}.
#' @return A \code{runPlan()} result whose \code{answer} holds the printed
#'   answer, the \code{facts} behind every number and the suggested next
#'   steps; \code{main} stays a data frame (a \code{genCor()} result for
#'   correlations), with \code{versions} and \code{code} for sources and the
#'   rerunnable script. A plan with \code{run = FALSE} or in local mode; a
#'   \code{gk_question} when a choice would change the result; or \code{NULL}
#'   when the request is out of scope, the user stops, or the model is
#'   unavailable.
#' @details The question, tables and conversation stay on this computer. The
#'   local model runs through Ollama at 127.0.0.1 and only reads the request;
#'   Genekitr checks genes, species, cohorts, region labels, ages, sample
#'   types and probes against its catalogs, runs the registered functions and
#'   writes the answer from the result tables by fixed rules. Cohorts,
#'   BrainSpan region labels and ages are checked with bundled catalogs. Only
#'   the HM450 probe precheck queries cBioPortal before running, sending the
#'   gene symbol and cohort code; it is listed in \code{plan$prechecks} and
#'   skipped when \code{local = TRUE}. Running queries the sources the plan
#'   names; a follow-up reuses data already read when the query is unchanged.
#'   A reply that picks a next step can add conditions, as in "the adjacent
#'   ages, but not 8 pcw"; they change the suggested plan before it runs. A
#'   next step that would add another region label, such as the label
#'   BrainSpan uses for thalamic samples at later ages, asks first and keeps the
#'   labels and their donor counts separate.
#'
#'   Genes and conditions are kept only when written in the request. Region,
#'   age and sample-type conditions, including exclusions, enter the plan. A
#'   condition without a filter, such as mutation status, sex or metastatic
#'   site, is raised as a question that names the missing data; if you
#'   continue, the answer states the population actually covered. Changes to
#'   a plan are listed as what changed and what was kept.
#'
#'   Saved projects are written to
#'   \code{getOption("genekitr.ask_dir")}, by default a folder under
#'   \code{tools::R_user_dir("genekitr", "data")}, and never leave this
#'   computer. A save keeps the confirmed plans, the data sources and
#'   versions, the rerun script and references to local files; resuming
#'   reads the data again and reports whether it matches the saved
#'   fingerprints. The chat and the data tables are saved only when asked,
#'   as in \code{"save the project with the chat and data tables"}. The answer language follows the question; set
#'   \code{options(genekitr.ask_lang = "zh")} or \code{"en"} to fix it.
#'
#'   Supported now: next steps for a gene list, human and mouse brain
#'   development expression, and same-sample methylation and RNA correlation
#'   in TCGA cohorts.
#' @seealso \code{\link{runPlan}()}, \code{\link{editPlan}()}, \code{\link{setModel}()}
#' @examples
#' \dontrun{
#' genAsk("Where is TCF7L2 expressed in the human brain at 12 pcw?")
#' genAsk("Then look at the adjacent ages")
#' genAsk("save")
#' # after restarting R
#' genAsk("continue where I left off")
#' genAsk("Mbp, Pdgfra and Tcf7l2: what can I do next?")
#' genAsk("do the first one")
#' genAsk("CD274 cg02823866 methylation and RNA in SKCM metastases", local = TRUE)
#' }
#' @export
genAsk <- function(question, previous, run = getOption("genekitr.ask_run", TRUE),
                   local = getOption("genekitr.ask_local", FALSE)) {
  if (!is.character(question) || length(question) != 1L || is.na(question) || !nzchar(trimws(question)) ||
      nchar(question) > 2000L) {
    stop("'question' must be one nonempty request of up to 2,000 characters.", call. = FALSE)
  }
  if (!isTRUE(local) && !isFALSE(local)) stop("'local' must be TRUE or FALSE.", call. = FALSE)
  question <- trimws(question)
  implicit <- missing(previous)
  if (implicit) previous <- if (askSessionOn()) askSession$current else NULL
  lang <- askLang(question, askLangOf(previous))
  run <- if (missing(run) && isTRUE(local)) FALSE else isTRUE(run)
  command <- askCommand(question)
  if (command == "resume") return(askResume(question, lang))
  if (command == "list") return(askListProjects(lang))
  if (command == "save") return(askSave(question, lang))
  base_result <- if (inherits(previous, "gk_result")) previous else if (inherits(previous, "gk_question")) {
    previous$state$base_result
  }
  base_plan <- if (inherits(previous, "gk_result")) previous$plan else if (inherits(previous, "gk_plan")) {
    previous
  } else if (inherits(previous, "gk_question")) previous$state$base_plan
  if (command == "run" && inherits(previous, "gk_plan")) {
    return(askDeliver(previous, question, lang, askSession$result, attr(previous, "base_plan"), run = TRUE))
  }
  out <- NULL
  if (inherits(previous, "gk_question")) {
    out <- askAnswer(question, previous, lang)
    if (inherits(out, "ask_unmatched")) {
      if (!implicit) {
        message(askT("pick_text", lang))
        return(previous)
      }
      out <- NULL
    } else {
      base_plan <- askOr(previous$state$base_plan, base_plan)
      return(askDeliver(out, question, lang, base_result, base_plan, run))
    }
  }
  if (!is.null(base_result)) {
    pick <- askFollow(question, base_result)
    if (!is.null(pick)) {
      pick <- askFollowConditions(pick, base_result, question, lang, local)
      if (!inherits(pick, "ask_reparse")) {
        out <- if (is.list(pick) && !is.null(pick$action)) askTakeSuggestion(pick, base_result, question, lang, local) else pick
        return(askDeliver(out, question, lang, base_result, base_result$plan, run))
      }
    }
  }
  prev_plan <- if (!is.null(base_plan)) askAsPlan(base_plan)
  intent <- askIntent(question, prev_plan)
  if (is.null(intent)) return(invisible(NULL))
  out <- askResolve(intent, question, prev_plan, local, lang)
  askDeliver(out, question, lang, base_result, prev_plan, run)
}

askLangOf <- function(x) {
  if (inherits(x, "gk_result") && !is.null(x$answer$lang)) return(x$answer$lang)
  if (inherits(x, "gk_question") && !is.null(x$state$lang)) return(x$state$lang)
  if (inherits(x, "gk_plan") && !is.null(attr(x, "lang"))) return(attr(x, "lang"))
  askSessionLang()
}

askSources <- c(genExpr = "BrainSpan / Allen", genMut = "cBioPortal", genCor = "", transId = "Genekitr annotation")

askDone <- function() structure(list(), class = "ask_done")

# Turn the outcome of a turn into what the user sees, and remember it.
askDeliver <- function(out, question, lang, base_result, base_plan, run) {
  if (inherits(out, "gk_question")) {
    out$state$lang <- askOr(out$state$lang, lang)
    if (is.null(out$state$base_result)) out$state$base_result <- base_result
    if (is.null(out$state$base_plan)) out$state$base_plan <- base_plan
    askRemember(out, question, lang)
    return(out)
  }
  if (!inherits(out, "gk_plan")) {
    if (askSessionOn() && !is.null(base_result)) askSession$current <- base_result
    return(invisible(NULL))
  }
  changes <- if (!is.null(base_plan) && !identical(base_plan$id, out$id)) askChanges(base_plan, out, lang)
  unchanged <- !is.null(base_plan) && (identical(base_plan$id, out$id) || (!is.null(changes) && !length(changes$changed)))
  if (unchanged && !is.null(base_result) && identical(base_result$plan$id, base_plan$id)) {
    # A follow-up that changes nothing keeps the current result instead of running it again.
    message(askT("no_change", lang))
    if (askSessionOn()) askSession$current <- base_result
    print(base_result)
    return(invisible(base_result))
  }
  if (!run) {
    attr(out, "lang") <- lang
    attr(out, "base_plan") <- base_plan
    calls <- unique(vapply(Filter(function(s) !is.null(s$call), out$steps), `[[`, "", "call"))
    sources <- unique(askSources[calls])
    if (!is.null(changes)) message(changes$text)
    message(askT("planned_only", lang, paste(sources[nzchar(sources)], collapse = ", ")))
    askRemember(out, question, lang)
    return(out)
  }
  result <- askRunPlan(out, reuse = base_result)
  result$answer <- askCompose(result, lang)
  result$changes <- changes
  askRemember(result, question, lang)
  result
}

askOrdinals <- c("\u4e00" = 1L, "\u4e8c" = 2L, "\u4e24" = 2L, "\u4e09" = 3L, "\u56db" = 4L, "\u4e94" = 5L, first = 1L, second = 2L, third = 3L,
                 fourth = 4L, fifth = 5L)

askPickNumber <- function(text) {
  q <- tolower(gsub("[\u3002.!\uff01?\uff1f ]+$", "", trimws(text)))
  zh <- regmatches(q, regexec("^(\u90a3\u5c31|\u5c31|\u90a3|\u597d\u7684?[\uff0c,]?\\s*|\u8bf7)?(\u505a|\u9009|\u770b|\u6267\u884c|\u7528|\u8981|\u8dd1)?\\s*(\u7b2c)?\\s*([1-9]|\u4e00|\u4e8c|\u4e24|\u4e09|\u56db|\u4e94)\\s*(\u4e2a|\u9879|\u6761|\u79cd|\u53f7)?(\u5427|\u95ee\u9898|\u9009\u9879)?$", q))[[1]]
  if (length(zh)) {
    k <- zh[5]
    return(if (grepl("^[1-9]$", k)) as.integer(k) else unname(askOrdinals[k]))
  }
  en <- regmatches(q, regexec("^(let'?s |please )?(do|pick|choose|run|take|go with|option|number|try)?\\s*(the |option |number )?(first|second|third|fourth|fifth|[1-9])(st|nd|rd|th)?( one| option| question)?( please)?$", q))[[1]]
  if (length(en)) {
    k <- en[5]
    return(if (grepl("^[1-9]$", k)) as.integer(k) else unname(askOrdinals[k]))
  }
  NA_integer_
}

# A reply that picks one of the suggested next steps, by number or by words.
askFollow <- function(question, result) {
  suggestions <- result$answer$suggestions
  if (!length(suggestions)) return(NULL)
  k <- askPickNumber(question)
  if (!is.na(k)) return(if (k <= length(suggestions)) suggestions[[k]])
  # "2\uff0c\u6392\u9664 8 pcw", "Option 3, but leave out MBP", "The second one, but only prenatal ages":
  # a number followed by further conditions.
  ordinal <- paste(names(askOrdinals), collapse = "|")
  lead <- regmatches(question, regexec(paste0(
    "^\\s*(\u7b2c|option|number|no\\.?|choice|#|the)?\\s*([1-9]|", ordinal, ")(st|nd|rd|th)?\\s*(\u4e2a|\u9879|\u6761|one|option)?\\s*",
    "[\uff0c,\u3001;\uff1b:\uff1a]\\s*\\S"), question, ignore.case = TRUE, perl = TRUE))[[1]]
  if (length(lead)) {
    k <- if (grepl("^[1-9]$", lead[3])) as.integer(lead[3]) else unname(askOrdinals[tolower(lead[3])])
    return(if (k <= length(suggestions)) suggestions[[k]])
  }
  if (nchar(question) > 80L) return(NULL)
  # New genes start a new question, unless the reply swaps or drops genes of a suggestion.
  new_genes <- setdiff(toupper(askGeneTokens(question)), toupper(result$plan$slots$genes$value))
  if (length(new_genes) && is.null(askGeneEdit(question, result$plan$slots$genes$value))) return(NULL)
  for (s in suggestions) if (grepl(s$keywords, question, ignore.case = TRUE, perl = TRUE)) return(s)
  NULL
}

# Conditions written in a follow-up that picks a suggestion, such as
# "\u90a3\u5c31\u770b\u76f8\u90bb\u51e0\u4e2a\u65f6\u671f\uff0c\u6392\u9664 8 pcw", change the suggested plan before it runs.
# Returns the suggestion with updated plans, or a question or stop when the
# conditions cannot be applied.
# Genes a reply adds, drops or swaps: "2\uff0c\u4f46\u57fa\u56e0\u6362\u6210 TCF7L2", "\u53bb\u6389 Mbp",
# "for Mbp instead of Pdgfra". Returns NULL when the reply names no gene change.
askGeneEdit <- function(question, genes) {
  sym <- "([A-Za-z][A-Za-z0-9-]{1,14})"
  grab <- function(pattern, at = 2L) {
    m <- regmatches(question, gregexpr(pattern, question, ignore.case = TRUE, perl = TRUE))[[1]]
    unlist(lapply(m, function(x) regmatches(x, regexec(pattern, x, ignore.case = TRUE, perl = TRUE))[[1]][at]))
  }
  gene_like <- function(x) {
    x <- x[!is.na(x) & grepl("^[A-Z]", x) & !toupper(x) %in% c("RNA", "DNA", "TCGA", "HM450", "PCW", "ISH", toupper(listStudies()$study))]
    x[!grepl("^cg[0-9]{8}$|^[EP][0-9]+(\\.5)?$|^V[0-9]$", x)]
  }
  # A written gene that is already in the plan, in any capitalization, also counts.
  words <- unlist(strsplit(question, "[^A-Za-z0-9-]+"))
  named <- unique(c(askGeneTokens(question), words[toupper(words) %in% toupper(genes)]))
  added <- gene_like(c(
    grab(paste0("(\u6362\u6210|\u6539\u6210|\u6362\u4e3a|\u6539\u4e3a|\u6539\u770b|\u6362\u770b|\u6539\u67e5|\u7528)\\s*(\u57fa\u56e0)?\\s*", sym), 4L),
    grab(paste0("\\b(?:for|with|to|use|on)\\s+", sym, "\\s+(?:instead|rather)"), 2L),
    grab(paste0("\\breplace\\s+\\S+\\s+with\\s+", sym), 2L),
    grab(paste0("\\bswitch(?: the gene)? to\\s+", sym), 2L),
    # After "add" or "also", only a symbol in gene form (MBP, Olig2), not an ordinary word.
    Filter(function(x) grepl("^[A-Z][A-Z0-9-]{2,}$|^[A-Z][a-z]*[0-9][A-Za-z0-9]*$", x),
           grab(paste0("(\u52a0\u4e0a|\u518d\u52a0|\u52a0\u5165|\u8fd8\u6709|\\badd|\\balso|\\bplus)\\s*(\u57fa\u56e0)?\\s*", sym), 4L))))
  dropped <- gene_like(c(
    grab(paste0("(\u53bb\u6389|\u5220\u6389|\u5220\u9664|\u4e0d\u8981|\u6392\u9664|\u53bb\u9664|\u62ff\u6389|\u9664\u53bb|\\bdrop|\\bremove|leave out|\\bwithout|\\bexclude|\\bexcept|\\bomit)\\s*(\u57fa\u56e0)?\\s*", sym), 4L),
    grab(paste0("\\b(?:instead of|rather than|in place of)\\s+", sym), 2L),
    grab(paste0("\\breplace\\s+", sym, "\\s+with"), 2L),
    grab(paste0(sym, "\\s*(?:\u6362\u6210|\u6539\u6210|\u6362\u4e3a|\u6539\u4e3a)"), 2L),
    named[vapply(named, function(g) askNegated(question, g), logical(1))]))
  swap <- grepl("\u6362\u6210|\u6539\u6210|\u6362\u4e3a|\u6539\u4e3a|\u66ff\u6362|\u4ee3\u66ff|\u66ff\u4ee3|instead|replace|swap|switch to|rather than|in place of",
                question, ignore.case = TRUE)
  # A gene written next to a swap word ("\u57fa\u56e0\u6362\u6210 TCF7L2") without a cue word still counts as added.
  if (swap && !length(added)) added <- setdiff(gene_like(named), c(dropped, genes))
  added <- added[!toupper(added) %in% toupper(c(genes, dropped))]
  dropped <- genes[toupper(genes) %in% toupper(dropped)]
  if (!length(added) && !length(dropped)) return(NULL)
  keep <- setdiff(genes, dropped)
  # "\u6362\u6210 X" with no gene named to drop replaces the whole gene list.
  value <- if (swap && length(added) && !length(dropped)) added else unique(c(keep, added))
  list(genes = value, added = added, dropped = dropped)
}

askFollowConditions <- function(s, result, question, lang, local) {
  if (!identical(s$action, "plan") || !inherits(s$plan, "gk_plan")) return(s)
  edit <- askGeneEdit(question, s$plan$slots$genes$value)
  if (!is.null(edit)) {
    if (!s$plan$task %in% c("dev_expression", "dev_timeline")) return(structure(list(), class = "ask_reparse"))
    if (!length(edit$genes)) {
      message(askT("genes_all_dropped", lang))
      return(askDone())
    }
    regene <- function(plan) {
      plan$slots$genes <- list(value = edit$genes, origin = "user")
      askFinish(plan, list(parent = result$plan$id, question = question, local = local, model = result$plan$model,
                           accepted = plan$slots$not_applied$value))
    }
    s$plan <- regene(s$plan)
    if (!is.null(s$choice)) s$choice$plans <- lapply(s$choice$plans, regene)
  }
  intent <- askGroundContext(askCheckIntent(list(task = "refine")), question, lang)
  mentions <- askRegionMentions(question)
  kept <- s$plan$slots$tissue$value
  new_regions <- is.data.frame(mentions) && nrow(mentions) > 0L &&
    any(mentions$negated | !mentions$label %in% kept)
  extra <- nzchar(intent$stage) || new_regions || nzchar(intent$sample_type) || nzchar(intent$probe)
  if (!extra) return(s)
  intent$model <- result$plan$model
  apply <- function(plan) {
    # The refined plan follows from the current result, so changes are listed against it.
    plan$id <- result$plan$id
    askRefine(intent, plan, intent$notes, question, local, lang)
  }
  s$plan <- apply(s$plan)
  if (!inherits(s$plan, "gk_plan")) return(s$plan)
  if (!is.null(s$choice)) {
    s$choice$plans <- lapply(s$choice$plans, apply)
    bad <- Filter(Negate(function(p) inherits(p, "gk_plan")), s$choice$plans)
    if (length(bad)) return(bad[[1]])
  }
  s
}

askTakeSuggestion <- function(s, result, question, lang, local) {
  zh <- lang == "zh"
  if (identical(s$action, "plan")) {
    if (!is.null(s$choice)) return(askChoiceQuestion(s, result, lang))
    return(s$plan)
  }
  if (identical(s$action, "probe")) {
    # "\u6362\u4e2a\u63a2\u9488\uff0c\u53ea\u770b\u539f\u53d1\u7076": the sample scope written with the pick is applied before the probe is chosen.
    intent <- askGroundContext(askCheckIntent(list(task = "refine", change_probe = TRUE)), question, lang)
    intent$change_probe <- TRUE
    intent$model <- result$plan$model
    return(askRefine(intent, result$plan, intent$notes, question, local, lang))
  }
  if (identical(s$action, "meth")) {
    intent <- askCheckIntent(list(task = "meth_rna", genes = list(s$detail$gene), study = s$detail$study))
    intent$model <- result$plan$model
    return(askResolve(intent, s$label, NULL, local, lang))
  }
  if (identical(s$action, "own_table")) {
    return(askQuestion(if (zh) "\u8bf7\u7ed9\u51fa\u4f60\u7684\u5dee\u5f02\u8868\u8fbe\u6216\u8868\u8fbe\u8868\u683c\u7684\u6587\u4ef6\u8def\u5f84\uff08\u53ea\u5728\u672c\u673a\u8bfb\u53d6\uff0c\u4e0d\u4f1a\u53d1\u9001\uff09\u3002" else
      "Give the path to your differential expression or expression table (read on this computer only).",
      NULL, "own_path", list(lang = lang, base_result = result, base_plan = result$plan)))
  }
  message(if (zh) "\u8fd9\u4e2a\u95ee\u9898\u9700\u8981\u7684\u6570\u636e\u5c1a\u672a\u63a5\u5165 genAsk()\uff0c\u4f1a\u5728\u540e\u7eed\u7248\u672c\u4e2d\u63a5\u5165\u3002" else
    "The data for this question are not yet connected to genAsk().")
  askDone()
}

# An answer to an age or region question written in words, read into the
# plan being built; genes, cohort and other conditions are kept.
askAnswerInWords <- function(answer, q, state) {
  if (identical(q$field, "stage_filter")) {
    stage <- askStagePhrase(answer)
    if (!nzchar(stage)) return(NULL)
    state$intent$stage <- stage
    state$intent$stage_negated <- startsWith(stage, "- ")
    state$intent$stage_filter <- NULL
    state$origin$stage <- "answer"
    return(askBuild(state))
  }
  if (identical(q$field, "tissue")) {
    mentions <- askRegionMentions(answer)
    if (!NROW(mentions) || !any(!mentions$negated)) return(NULL)
    state$intent$regions <- mentions
    state$intent$region <- ""
    state$intent$region_negated <- FALSE
    state$intent$tissue <- NULL
    return(askBuild(state))
  }
  NULL
}

# Read a continue-or-stop reply in words. A negated "continue" ("\u4e0d\u7ee7\u7eed", "Don't continue",
# "\u4e0d\u8981\u518d\u505a\u4e86") means stop. Returns "continue", "stop", or NA when the reply says both or neither.
askConfirmReply <- function(answer) {
  negated_go <- paste0("(\u4e0d|\u522b|\u4e0d\u8981|\u4e0d\u60f3|\u4e0d\u7528|\u65e0\u9700|\u6ca1\u5fc5\u8981|\u5148\u4e0d|\u6682\u4e0d)\\s*(\u518d|\u8981)?\\s*(\u7ee7\u7eed|\u63a5\u7740|\u505a|\u7b97|\u5206\u6790|\u8dd1|\u6267\u884c|\u67e5|\u770b|\u8fdb\u884c|\u884c|\u53ef\u4ee5)|",
                       "\\b(don'?t|do not|never|no need to|not)\\s+(\\w+\\s+)?(continue|proceed|go ahead|run|do it|bother)\\b")
  stop_words <- paste0("\u505c\u6b62|\u505c\u4e0b|\u7b97\u4e86|\u53d6\u6d88|\u4f5c\u7f62|\u4e0d\u7528\u4e86|\u4e0d\u505a\u4e86|\\bstop\\b|\\bcancel|never ?mind|forget it|",
                       "^\\s*no\\b|\\bnot now\\b|\\babort")
  go_words <- paste0("\u7ee7\u7eed|\u63a5\u7740|\u7167\u6837|\u8fd8\u662f(\u505a|\u7b97|\u770b|\u8dd1|\u67e5)|\u6ca1\u5173\u7cfb|\u53ef\u4ee5|\u6539\u67e5|\u5c31\u67e5|^\\s*\u884c|\u597d\u7684?|\u6267\u884c\u5427|",
                     "\\bcontinue|\\bproceed|go ahead|\\bok(ay)?\\b|\\byes\\b|run it|anyway|that'?s fine")
  negated <- grepl(negated_go, answer, ignore.case = TRUE, perl = TRUE)
  rest <- gsub(negated_go, " ", answer, ignore.case = TRUE, perl = TRUE)
  stop_hit <- negated || grepl(stop_words, rest, ignore.case = TRUE, perl = TRUE)
  go_hit <- grepl(go_words, rest, ignore.case = TRUE, perl = TRUE)
  if (stop_hit == go_hit) return(NA_character_)
  if (stop_hit) "stop" else "continue"
}

askAnswer <- function(answer, q, lang = askOr(q$state$lang, "en")) {
  state <- q$state
  state$lang <- askOr(state$lang, lang)
  lang <- state$lang
  if (identical(q$field, "genes")) {
    intent <- askIntent(paste(state$question, answer), NULL)
    if (is.null(intent)) return(askDone())
    return(askResolve(intent, paste(state$question, answer), NULL, isTRUE(state$local), lang))
  }
  if (identical(q$field, "own_path")) {
    path <- gsub("^[\"'\u300c]|[\"'\u300d]$", "", answer)
    if (!file.exists(path)) {
      message(if (lang == "zh") paste0("\u627e\u4e0d\u5230\u6587\u4ef6\uff1a", path) else paste0("File not found: ", path))
      return(q)
    }
    return(choosePlan(state$base_result, 2, data = path))
  }
  if (q$field %in% c("probe", "probe_local") && grepl("^cg[0-9]{8}$", answer)) {
    if (q$field == "probe" && !answer %in% q$options$label) {
      message(askT("not_listed_probe", lang, answer))
      return(q)
    }
    state$intent$probe <- answer
    state$origin$probe <- "answer"
    return(askBuild(state))
  }
  options <- q$options
  pick <- suppressWarnings(as.integer(answer))
  if (is.na(pick)) pick <- askPickNumber(answer)
  if (is.na(pick) && identical(q$field, "sample_type") && isTRUE(state$keep_scope)) {
    # "\u7ee7\u7eed" keeps the current samples; "\u4e0d\u7ee7\u7eed" stops before any data are read.
    reply <- askConfirmReply(answer)
    if (identical(reply, "stop")) {
      message(askT("stopped", lang))
      return(askDone())
    }
    if (identical(reply, "continue")) pick <- 1L
  }
  state$keep_scope <- NULL
  if (is.na(pick) && identical(q$field, "condition")) {
    pick <- askConfirmReply(answer)
    if (is.na(pick)) {
      # Neither clearly continue nor clearly stop: keep the question open, nothing runs.
      message(askT("cond_unclear", lang))
      return(q)
    }
    pick <- match(pick, unlist(options$value))
  }
  if (is.na(pick)) {
    english <- askTranslate(answer, c(askSynonyms$study, askSynonyms$region, askSynonyms$sample_type))
    text <- tolower(gsub("[\u7684\u5427\u3002.!\uff01]+$", "", answer))
    hits <- which(grepl(text, tolower(options$label), fixed = TRUE) |
                    grepl(tolower(english), tolower(options$label), fixed = TRUE))
    # Genes and probes are identifiers: "CD27" must not pick "CD274". Cohort options carry names, so
    # descriptive replies such as "\u76ae\u80a4\u7684" still match them.
    if (q$field %in% c("genes_one", "probe")) hits <- integer()
    if (length(hits) != 1L) {
      # "Just CD274": the reply names exactly one option.
      reply <- tolower(answer)
      named <- which(vapply(tolower(options$label), function(l) {
        if (nchar(l) < 2L) return(FALSE)
        at <- gregexpr(l, reply, fixed = TRUE)[[1]]
        if (at[1] < 0) return(FALSE)
        # Whole word only: "cd274" in "just cd274", not "cd2" in "cd274".
        any(vapply(at, function(p) {
          !grepl("[a-z0-9]", substr(reply, p - 1L, p - 1L)) && !grepl("[a-z0-9]", substr(reply, p + nchar(l), p + nchar(l)))
        }, logical(1)))
      }, logical(1)))
      # "\u4e0d\u8981 CD274", "Not CD274": a negated option is left out, and the rest must still be named.
      if (q$field %in% c("genes_one", "probe")) {
        negated <- named[vapply(named, function(k) askNegatedOption(reply, tolower(options$label[k])), logical(1))]
        if (length(negated)) {
          named <- setdiff(named, negated)
          if (length(named) != 1L) {
            message(askT("option_negated", lang, paste(options$label[negated], collapse = ", "),
                         paste(setdiff(options$label, options$label[negated]), collapse = ", ")))
            return(q)
          }
        }
      }
      if (length(named) == 1L) hits <- named
    }
    if (length(hits) != 1L) {
      # "4 \u5c81", "\u6539\u7528\u7736\u989d\u76ae\u5c42": an age or region written in words updates the current plan.
      read <- askAnswerInWords(answer, q, state)
      if (!is.null(read)) return(read)
      return(structure(list(), class = "ask_unmatched"))
    }
    pick <- options$choice[hits]
  }
  if (!pick %in% options$choice) {
    message(askT("pick_number", lang, max(options$choice)))
    return(q)
  }
  value <- options$value[[match(pick, options$choice)]]
  # A choice between finished plans returns the chosen plan.
  if (q$field == "plan_choice") return(value)
  if (q$field == "condition") {
    if (identical(value, "stop")) {
      message(askT("stopped", lang))
      return(askDone())
    }
    state$accepted <- c(state$accepted, state$pending_condition)
    state$notes <- c(state$notes, askT("note_not_applied", lang, state$pending_condition))
  } else if (q$field == "probe_local") {
    state$local <- FALSE
    state$notes <- c(state$notes, askT("note_probe_allowed", lang))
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
askGroundContext <- function(intent, question, lang = "en") {
  notes <- character()
  squash <- function(x) gsub("\\s+", "", tolower(x))
  # "Add 16 and 17 pcw" writes 16 pcw as well.
  text <- c(squash(question), squash(askSpellListed(question)))
  written <- function(value) nzchar(value) && any(grepl(squash(value), text, fixed = TRUE))
  for (field in askTextFields) intent[[field]] <- askOr(intent[[field]], "")
  intent$change_probe <- isTRUE(intent$change_probe)
  ignored <- list()
  for (field in askTextFields) {
    if (nzchar(intent[[field]]) && !written(intent[[field]])) {
      # A placeholder such as "unknown" is no value, so it is dropped without a note.
      if (!grepl("^\\s*(unknown|none|null|n/?a|not specified|\u672a\u77e5|\u65e0|\u4e0d\u9650)\\s*$", intent[[field]], ignore.case = TRUE)) {
        notes <- c(notes, askT("note_ignored_field", lang, field, intent[[field]]))
        ignored[[length(ignored) + 1L]] <- list(value = intent[[field]], note = notes[length(notes)])
      }
      intent[[field]] <- ""
    }
  }
  intent$ignored <- ignored
  found <- function(table) {
    key <- askMatchKey(question, table)
    if (nzchar(key)) regmatches(question, regexpr(key, question, ignore.case = TRUE)) else ""
  }
  # The longest synonym wins over a shorter model copy, e.g. hypothalamus over thalamus.
  region <- found(askSynonyms$region)
  if (!nzchar(intent$region) || (nzchar(region) && grepl(intent$region, region, fixed = TRUE))) intent$region <- region
  # "\u5c11\u7a81\u80f6\u8d28\u7ec6\u80de" is a cell type, which region-level data cannot select; it is raised as a condition.
  if (nzchar(intent$region) && grepl(askCellTypePattern, intent$region, ignore.case = TRUE, perl = TRUE)) intent$region <- region
  # Words for "brain" or "adult brain", in Chinese or English, name the whole brain, not a region.
  whole <- "^(\u4eba\u7c7b|\u4eba|\u6210\u4eba|\u6210\u5e74|\u80ce\u513f|\u5c0f\u9f20|\u9f20)?(\u7684)?(\u5168|\u6574\u4e2a)?(\u5927)?\u8111(\u90e8)?$|^(the )?((whole|entire|human|developing|adult|fetal|mouse) )*brains?$"
  if (nzchar(intent$region) && !nzchar(askMatchKey(intent$region, askSynonyms$region)) &&
      grepl(whole, intent$region, ignore.case = TRUE)) {
    intent$region <- ""
  }
  # A cohort written by its full name, such as "colon adenocarcinoma", names one cohort.
  studies <- listStudies()
  named <- askNamedCohorts(question)
  if (length(named) == 1L && !toupper(sub("^TCGA[-_ ]?", "", intent$study)) %in% studies$study) intent$study <- named
  if (!nzchar(intent$study)) {
    # A written cohort code is more specific than a cancer name.
    codes <- regmatches(question, gregexpr("\\b(TCGA[-_ ]?)?[A-Z]{2,5}\\b", question, perl = TRUE))[[1]]
    codes <- codes[toupper(sub("^TCGA[-_ ]?", "", codes)) %in% listStudies()$study]
    intent$study <- if (length(codes)) codes[1] else found(askSynonyms$study)
  }
  stage <- askStagePhrase(question)
  # R's reading wins when it covers the model's copy in either direction, e.g. "P4 \u9664\u5916" within "\u51fa\u751f\u540e - P4".
  parts <- squash(trimws(strsplit(stage, " [-+&] ")[[1]]))
  overlap <- nzchar(stage) && (grepl(squash(intent$stage), squash(stage), fixed = TRUE) ||
                                 any(vapply(parts, function(x) nzchar(x) && grepl(x, squash(intent$stage), fixed = TRUE), logical(1))))
  if (!nzchar(intent$stage) || overlap) intent$stage <- stage
  # "All ages" is not an age filter, whatever words the model copied.
  if (!nzchar(stage) && askAllAges(question)) intent$stage <- ""
  if (!nzchar(intent$probe)) {
    probe <- regmatches(question, regexpr("cg[0-9]{8}", question))
    if (length(probe)) intent$probe <- probe
  }
  stripped <- askStripRegions(question)
  if (nzchar(intent$sample_type) && !grepl(intent$sample_type, stripped, fixed = TRUE)) intent$sample_type <- ""
  # Patient descriptions ("\u505a\u8fc7\u653e\u5c04\u6027\u7898\u6cbb\u7597\u7684\u60a3\u8005") are conditions, not sample types.
  if (nzchar(intent$sample_type) && !nzchar(askMatchKey(askStripRegions(intent$sample_type), askSynonyms$sample_type)) &&
      grepl("\u60a3\u8005|\u75c5\u4eba|\u6cbb\u7597|\u5316\u7597|\u7537|\u5973|\u5c81|\u5438\u70df|\u5206\u671f|\u7ea7|patients?|treat|therap|smok|\\bmales?\\b|females?|\\bage|over [0-9]+|stage|grade",
            intent$sample_type, ignore.case = TRUE, perl = TRUE)) {
    if (!nzchar(intent$other_condition)) intent$other_condition <- intent$sample_type
    intent$sample_type <- ""
  }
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

askResolve <- function(intent, question, previous, local = FALSE, lang = "en") {
  intent <- askGroundContext(intent, question, lang)
  previous_genes <- if (!is.null(previous)) previous$slots$genes$value else character()
  read_genes <- character()
  if (!length(intent$genes) && intent$task %in% c("explore", "dev_expression", "meth_rna")) {
    read_genes <- askGeneTokens(question)
    intent$genes <- read_genes
  }
  grounded <- askGroundGenes(intent$genes, question, previous_genes)
  notes <- c(if (length(grounded$dropped)) {
    askT("note_ignored_gene", lang, paste(grounded$dropped, collapse = ", "))
  }, if (length(grounded$in_condition)) {
    askT("note_condition_gene", lang, paste(grounded$in_condition, collapse = ", "))
  }, if (length(read_genes)) {
    askT("note_read_gene", lang, paste(read_genes, collapse = ", "))
  }, intent$notes)
  task <- intent$task
  # Without new genes, a request made on top of an earlier plan changes that plan.
  if (task == "refine" || (!is.null(previous) && task != "unsupported" && !length(grounded$genes))) {
    if (is.null(previous)) task <- "clarify" else return(askRefine(intent, previous, notes, question, local, lang))
  }
  if (task == "unsupported") {
    message(askT("unsupported", lang))
    return(askDone())
  }
  genes <- grounded$genes
  if (task == "clarify" || !length(genes)) {
    return(askQuestion(askT("genes_q", lang), NULL, "genes",
                       list(question = question, notes = notes, local = local, lang = lang)))
  }
  org <- askInferOrg(genes, intent$organism)
  state <- list(task = task, question = question, notes = notes, model = intent$model, local = local, lang = lang,
                parent = if (!is.null(previous)) previous$id, accepted = character(),
                conditions = askConditions(task, intent, org$value),
                intent = askIntentState(intent, question, genes, org$value),
                origin = list(genes = "user", org = org$origin, org_why = org$why))
  if (task == "explore" && !length(askNamedCohorts(question)) && !nzchar(intent$study) &&
      (nzchar(intent$stage) || (org$value == "human" && NROW(state$intent$regions) > 0L))) {
    # A gene list with a brain region or age asks for expression there; run it and offer next steps.
    state$task <- "dev_expression"
    state$conditions <- askConditions("dev_expression", intent, org$value)
    return(askBuild(state))
  }
  if (task == "explore") {
    cohort <- askNamedCohorts(question)
    if (!length(cohort) && nzchar(intent$study)) {
      codes <- toupper(sub("^TCGA[-_ ]?", "", intent$study))
      cohort <- codes[codes %in% listStudies()$study]
    }
    if (length(cohort) == 1L) state$study <- cohort
    context <- unique(c(intent$region, intent$stage, intent$sample_type, intent$other_condition))
    state$context <- context[nzchar(context)]
    if (length(state$context)) {
      state$notes <- c(state$notes, askT("note_context", lang, paste(state$context, collapse = "', '")))
    }
  }
  if (task == "meth_rna" && nzchar(intent$probe)) state$origin$probe <- "user"
  askBuild(state)
}

# Resolved conditions carried in the planning state.
askIntentState <- function(intent, question, genes, org) {
  terms <- askSampleTerms(question)
  list(genes = genes, org = org, study = intent$study, region = intent$region,
       regions = if (org == "human") askRegionMentions(question),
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
  # A cohort named with the gene list is offered as a TCGA question.
  if (!is.null(state$study)) plan$slots$study <- list(value = state$study, origin = "user")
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
  lang <- askOr(state$lang, "en")
  org <- i$org
  catalog <- if (org == "mouse") askMouseStages else unique(askBrainSpanCoverage()$stage)
  catalog <- catalog[order(askStageDays(catalog))]
  if (is.null(i$stage_filter) && nzchar(i$stage)) {
    resolved <- askResolveStage(i$stage, org, catalog, isTRUE(i$stage_negated))
    atlas <- if (org == "mouse") "Allen mouse" else "BrainSpan"
    if (is.null(resolved)) {
      return(askStageQuestion(org, catalog, state, askT("stage_unread", lang, i$stage, atlas)))
    }
    if (!length(resolved$stages)) {
      return(askStageQuestion(org, catalog, state, askT("stage_none", lang, atlas, i$stage, catalog[1],
                                                       catalog[length(catalog)])))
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
    if (!nrow(d)) return(askT("no_samples_at", lang))
    d <- d[order(askStageDays(d$stage)), , drop = FALSE]
    askT("coverage", lang, d$stage[1], d$stage[nrow(d)], nrow(d), as.integer(max(d$donors)))
  }
  tissue <- i$tissue
  exclude <- NULL
  mentions <- i$regions
  region_text <- i$region
  if (is.null(tissue) && is.data.frame(mentions) && nrow(mentions)) {
    # Regions written out by name are used as written, including several at once.
    include <- unique(mentions$label[!mentions$negated])
    drop <- unique(mentions$label[mentions$negated])
    if (!length(include) || any(include %in% cov$group)) {
      broader <- if (length(include) == 1L) unname(askBroaderLabels[include])
      if (length(broader) && !is.na(broader) && broader %in% cov$group && include %in% cov$group &&
          min(askStageDays(cov$stage[cov$group == broader])) < min(askStageDays(cov$stage[cov$group == include]))) {
        # Early samples of this area were dissected more broadly; ask once whether to include them.
        state$intent <- i
        options <- askOptions(c(askT("only", lang, askRegionText(include, lang)),
                                paste(askRegionText(include, lang), "+", askRegionText(broader, lang))),
                              c(describe(include), paste0(askRegionText(broader, lang), ": ", describe(broader))),
                              list(include, c(include, broader)))
        return(askQuestion(askT("tissue_broader", lang, askRegionText(broader, lang), askRegionText(include, lang)),
                           options, "tissue", state))
      }
      successor <- if (length(include) == 1L) unname(askSuccessorLabels[include])
      if (length(successor) && !is.na(successor) && successor %in% cov$group && !successor %in% drop) {
        # Later samples carry another label of different extent; ask once whether to include it.
        state$intent <- i
        options <- askOptions(c(askT("only", lang, askRegionText(include, lang)),
                                paste(askRegionText(include, lang), "+", askRegionText(successor, lang))),
                              c(describe(include), paste0(askRegionText(successor, lang), ": ", describe(successor))),
                              list(include, c(include, successor)))
        return(askQuestion(askT("tissue_successor", lang, askRegionText(include, lang), askRegionText(successor, lang)),
                           options, "tissue", state))
      }
      if (length(include)) {
        tissue <- include
        state$origin$tissue <- "user"
        region_text <- paste(unique(mentions$text[!mentions$negated]), collapse = ", ")
      }
      if (length(drop)) exclude <- drop
      i$region <- ""
    }
  }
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
        options <- askOptions(c(askT("only", lang, askRegionText(matched, lang)),
                                paste(askRegionText(matched, lang), "+", askRegionText(broader, lang))),
                              c(describe(matched), paste0(askRegionText(broader, lang), ": ", describe(broader))),
                              list(matched, c(matched, broader)))
        return(askQuestion(askT("tissue_broader", lang, askRegionText(broader, lang), askRegionText(matched, lang)),
                           options, "tissue", state))
      }
      tissue <- matched
      state$origin$tissue <- "user"
    } else {
      elsewhere <- setdiff(unique(coverage$group[grepl(pattern, coverage$group, ignore.case = TRUE)]), matched)
      candidates <- if (length(matched)) matched else labels
      details <- unname(vapply(candidates, describe, character(1)))
      values <- as.list(candidates)
      candidates <- askRegionLabel(candidates, lang)
      if (length(matched) > 1L) {
        candidates <- c(candidates, askT("all_these", lang))
        details <- c(details, "")
        values <- c(values, list(matched))
      }
      text <- if (length(matched)) {
        askT("tissue_multi", lang, i$region, length(matched))
      } else if (length(elsewhere)) {
        askT("tissue_absent_at", lang, i$region, paste(askRegionText(elsewhere, lang), collapse = "; "))
      } else askT("tissue_none", lang, i$region)
      return(askQuestion(text, askOptions(candidates, details, values), "tissue", state))
    }
  }
  slots <- list(genes = list(value = i$genes, origin = "user"), org = list(value = "human", origin = state$origin$org))
  keep <- list()
  if (!is.null(tissue)) {
    slots$tissue <- list(value = tissue, origin = askOr(state$origin$tissue, "answer"),
                         text = if (nzchar(region_text)) region_text)
    keep <- c(keep, list(list(column = "group", op = "in", value = "{tissue}")))
  }
  if (!is.null(exclude)) {
    slots$exclude_tissue <- list(value = exclude, origin = "user",
                                 text = if (is.data.frame(mentions) && any(mentions$negated)) {
                                   paste(unique(mentions$text[mentions$negated]), collapse = ", ")
                                 } else region_text)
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
  lang <- askOr(state$lang, "en")
  if (length(i$genes) != 1L) {
    options <- askOptions(i$genes, rep("", length(i$genes)), as.list(i$genes))
    return(askQuestion(askT("genes_one", lang), options,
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
        text <- if (nzchar(i$study)) askT("cohort_multi", lang, i$study, nrow(hits)) else askT("cohort_any", lang)
        return(askQuestion(text, askOptions(paste(hits$study, hits$name), askCohortNote(hits$study, lang),
                                            as.list(hits$study)), "study_code", state))
      }
    }
  }
  # Probe list: the only network precheck, skipped in local planning
  probes <- NULL
  cached <- state$probe_table
  if (!is.null(cached) && identical(attr(cached, "key"), paste(gene, i$study_code))) {
    probes <- cached
  } else if (!isTRUE(state$local)) {
    message(askT("precheck", lang, gene, i$study_code))
    probes <- tryCatch(suppressMessages(genMut(gene, study = i$study_code, output = "probes")), error = function(e) e)
    if (inherits(probes, "error")) {
      # The data source cannot serve this cohort: say so instead of stopping with an error.
      message(askT("precheck_failed", lang, gene, i$study_code, conditionMessage(probes)))
      return(askDone())
    }
    if (!nrow(probes)) {
      message(askT("probe_none", lang, gene, i$study_code))
      return(askDone())
    }
    attr(probes, "key") <- paste(gene, i$study_code)
    state$probe_table <- probes
    state <- askRecordPrecheck(state, "genMut(output = 'probes')", paste0(gene, "; ", i$study_code))
  }
  types <- if (!is.null(probes)) unique(probes$sample_type) else askTcgaTypes
  type_detail <- function(t) {
    if (is.null(probes)) return(askT("not_checked", lang))
    askT("paired_n", lang, max(probes$paired_n[probes$sample_type == t]))
  }
  type_detail_or <- function(t) if (nzchar(t)) type_detail(t) else ""
  sample_question <- function(text) {
    state$intent <- i
    askQuestion(text, askOptions(c(askSampleLabel(types, lang), askT("all_types", lang)),
                                 c(vapply(types, type_detail, ""), ""), c(as.list(types), list(""))),
                "sample_type", state)
  }
  # Widened to several types: all of the cohort's types means no filter.
  if (isTRUE(i$sample_union) && length(i$sample_include) > 1L) {
    # An added type the cohort lacks: say so and let the user decide before anything runs.
    missing <- setdiff(i$sample_include, types)
    if (length(missing)) {
      keep <- intersect(i$sample_include, types)
      current <- if (length(keep) == 1L) keep else ""
      i$sample_union <- FALSE
      i$sample_include <- character()
      i$sample_exclude <- character()
      state$intent <- i
      state$keep_scope <- TRUE
      paired <- vapply(types, function(t) paste(askSampleText(t, lang), max(probes$paired_n[probes$sample_type == t])), "")
      text <- askT("sample_add_absent", lang, i$study_code, askJoin(askSampleText(missing, lang), lang), gene,
                   paste(if (is.null(probes)) types else paired, collapse = if (lang == "zh") "\u3001" else ", "))
      message(text)
      keep_label <- askT("keep_scope", lang, if (nzchar(current)) askSampleText(current, lang) else askT("all_types", lang))
      others <- setdiff(types, current)
      return(askQuestion(text, askOptions(c(keep_label, askSampleLabel(others, lang), if (nzchar(current)) askT("all_types", lang)),
                                          c(type_detail_or(current), vapply(others, type_detail, ""), if (nzchar(current)) ""),
                                          c(list(current), as.list(others), if (nzchar(current)) list(""))),
                         "sample_type", state))
    }
    i$sample_exclude <- if (all(types %in% i$sample_include)) character() else setdiff(types, i$sample_include)
    i$sample_include <- character()
  }
  # Sample type: written types must be recognized and present in the cohort
  if (is.null(i$sample_type)) {
    include <- i$sample_include
    if (nzchar(askOr(i$sample_text, "")) && !length(include) && !length(i$sample_exclude)) {
      return(sample_question(askT("sample_unmatched", lang, i$sample_text)))
    }
    if (length(include) > 1L) {
      return(sample_question(askT("sample_multi", lang, askJoin(askSampleText(include, lang), lang))))
    }
    i$sample_type <- if (length(include)) include else ""
  }
  if (nzchar(i$sample_type) && !i$sample_type %in% types) {
    return(sample_question(askT("sample_absent", lang, i$study_code, askSampleText(i$sample_type, lang), gene)))
  }
  exclude <- if (!nzchar(i$sample_type)) intersect(askOr(i$sample_exclude, character()), types) else character()
  absent <- setdiff(askOr(i$sample_exclude, character()), types)
  if (!nzchar(i$sample_type) && length(absent)) {
    state$notes <- c(state$notes, askT("note_absent_exclude", lang, i$study_code,
                                       paste(askSampleText(absent, lang), collapse = ", ")))
  }
  remaining <- setdiff(types, exclude)
  if (length(exclude) && !length(remaining)) {
    return(sample_question(askT("sample_none_left", lang, paste(askSampleText(exclude, lang), collapse = ", "))))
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
    if (lang == "zh") {
      return(paste0(ifelse(is.na(d$region[1]), "\u672a\u6ce8\u91ca", d$region[1]), "\uff1b\u914d\u5bf9 ",
                    paste(paste(askSampleText(d$sample_type, lang), d$paired_n), collapse = "\u3001")))
    }
    paste0(ifelse(is.na(d$region[1]), "unannotated", d$region[1]), "; paired ",
           paste(paste(d$sample_type, d$paired_n), collapse = ", "))
  }
  previous_probe <- i$previous_probe
  needs_probe <- !nzchar(i$probe) || isTRUE(i$change_probe) && identical(i$probe, previous_probe)
  if (nzchar(i$probe) && !needs_probe && !is.null(probes) && !(i$probe %in% ids)) {
    state$notes <- c(state$notes, askT("note_not_probe", lang, i$probe, gene, i$study_code))
    needs_probe <- TRUE
  }
  if (needs_probe) {
    i$change_probe <- FALSE
    i$previous_probe <- NULL
    state$intent <- i
    if (is.null(probes)) {
      options <- askOptions(askT("probe_query", lang, gene, i$study_code), "", list("online"))
      return(askQuestion(askT("probe_local", lang, gene), options, "probe_local", state))
    }
    choices <- setdiff(ids, previous_probe)
    if (!is.null(previous_probe)) {
      # A switch is checked in the sample scope it will run in: probes without paired samples there are left out.
      scope <- if (nzchar(i$sample_type)) i$sample_type else setdiff(types, exclude)
      choices <- choices[vapply(choices, function(id) {
        sum(probes$paired_n[probes$probe == id & probes$sample_type %in% scope], na.rm = TRUE) > 0
      }, logical(1))]
    }
    if (!length(choices)) {
      # A data boundary, not an error: say what is missing and what can be asked instead.
      message(askT(if (is.null(previous_probe)) "probe_none" else "probe_no_other", lang, gene, i$study_code))
      return(askDone())
    }
    if (!is.null(previous_probe) && length(choices) == 1L) {
      # One usable alternative: use it, and say which one and how many pairs it has.
      i$probe <- choices
      state$intent <- i
      state$origin$probe <- "only alternative"
      note <- askT("note_probe_only", lang, choices, pair_text(choices))
      message(note)
      state$notes <- c(state$notes, note)
    } else {
      text <- if (!is.null(previous_probe)) askT("probe_instead", lang) else
        askT("probe_list", lang, gene, length(choices), i$study_code)
      return(askQuestion(text, askOptions(choices, unname(vapply(choices, pair_text, character(1))), as.list(choices)),
                         "probe", state))
    }
  }
  if (is.null(probes)) {
    state$notes <- c(state$notes, askT("note_probe_unchecked", lang, i$probe))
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

# A follow-up that adds to the current selection instead of replacing it.
# "\u4e0d\u8981 CD274", "not CD274", "I don't want CD274": the option is named after a negation in the same clause.
askNegatedOption <- function(reply, label) {
  at <- gregexpr(label, reply, fixed = TRUE)[[1]]
  any(vapply(at, function(p) {
    before <- substr(reply, 1L, p - 1L)
    clause <- sub(".*[,\uff0c;\uff1b\u3002.!?]", "", before)
    grepl(paste0("(\u4e0d\u8981|\u4e0d\u9009|\u522b\u9009|\u522b\u7528|\u4e0d\u7528|\u522b|\u4e0d\u60f3\u8981?|\u6392\u9664|\u53bb\u6389|\u9664\u4e86|\u4e0d\u662f|",
                 "\\bnot\\b|\\bno\\b|n't (want|need|use|pick|choose)|\\bwithout\\b|\\bexcept\\b|\\bexclude\\b|\\bskip\\b|\\bdrop\\b|other than|rather than)",
                 "\\s*(the\\s+)?(gene|probe|\u57fa\u56e0|\u63a2\u9488)?\\s*$"), clause, ignore.case = TRUE, perl = TRUE)
  }, logical(1)))
}

askAddsTo <- function(question) {
  grepl("(\u4e5f|\u4e00\u5e76|\u540c\u65f6|\u8fd8\u8981?|\u987a\u4fbf)(\u7eb3\u5165|\u5305\u62ec|\u52a0\u5165|\u7b97\u4e0a|\u5e26\u4e0a)|\u518d\u52a0\u4e0a|\u518d\u52a0|\u52a0\u4e0a|\u6dfb\u52a0|\u589e\u52a0|\u8865\u4e0a|\u4e5f\u770b|\u4e5f\u52a0|\u4e00\u8d77\u770b|\u540c\u65f6\u770b|\u5305\u62ec.{0,12}\u5728\u5185|\\badd(ing)?\\b|\\balso\\b|\\bplus\\b|as well|in addition|together with",
        question, ignore.case = TRUE, perl = TRUE)
}

askRefine <- function(intent, previous, notes, question, local, lang = "en") {
  value <- function(name) previous$slots[[name]]$value
  org <- askOr(value("org"), "human")
  # A value the model copied from the current plan is kept by the plan, so it is not reported as ignored.
  kept <- tolower(unlist(lapply(previous$slots, function(s) as.character(unlist(s$value)))))
  for (item in intent$ignored) if (tolower(item$value) %in% kept) notes <- setdiff(notes, item$note)
  state <- list(task = previous$task, question = question, notes = notes, model = intent$model, local = local,
                lang = lang, parent = previous$id, accepted = askOr(value("not_applied"), character()),
                origin = list(org = askOr(previous$slots$org$origin, "user")))
  fresh <- askIntentState(intent, question, value("genes"), org)
  if (previous$task %in% c("dev_expression", "dev_timeline")) {
    state$task <- "dev_expression"
    state$conditions <- askConditions("dev_expression", intent, org)
    state$intent <- fresh
    earlier <- if (!is.null(value("stage_suffix"))) {
      stages <- unique(askBrainSpanCoverage()$stage)
      stages[endsWith(stages, "pcw")]
    } else value("stages")
    if (startsWith(intent$stage, "- ") && length(earlier)) {
      # "\u6392\u9664 8 pcw" removes ages from the earlier filter instead of starting from all ages.
      resolved <- askResolveStage(intent$stage, org, earlier)
      if (!is.null(resolved)) {
        if (!length(resolved$stages)) {
          message(askT("stage_all_excluded", lang, intent$stage))
          return(askDone())
        }
        before <- askOr(previous$slots$stages$text, askOr(previous$slots$stage_suffix$text, paste(earlier, collapse = ", ")))
        state$intent$stage_filter <- list(stages = resolved$stages, text = paste(before, intent$stage),
                                          why = "the earlier ages minus the excluded ages")
        state$origin$stage <- "user"
      }
    } else if (nzchar(intent$stage) && length(earlier) && askAddsTo(question)) {
      # "\u518d\u52a0\u4e0a 8 \u5c81", "Add 16 and 17 pcw": the new ages join the earlier ones.
      catalog <- if (org == "mouse") askMouseStages else unique(askBrainSpanCoverage()$stage)
      catalog <- catalog[order(askStageDays(catalog))]
      added <- askResolveStage(intent$stage, org, catalog)
      if (!is.null(added) && length(added$stages)) {
        before <- askOr(previous$slots$stages$text, askOr(previous$slots$stage_suffix$text, paste(earlier, collapse = ", ")))
        state$intent$stage_filter <- list(stages = catalog[catalog %in% c(earlier, added$stages)],
                                          text = paste(before, "+", intent$stage), why = "the earlier ages plus the added ages")
        state$origin$stage <- "user"
      }
    } else if (!nzchar(intent$stage) && !askAllAges(question)) {
      # Keep the earlier age filter unless the request changes it or asks for all ages.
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
    written_regions <- is.data.frame(fresh$regions) && nrow(fresh$regions) > 0L
    dropped_only <- written_regions && all(fresh$regions$negated)
    if (dropped_only && !is.null(value("tissue")) && length(setdiff(value("tissue"), fresh$regions$label))) {
      # "\u4e0d\u8981\u4e18\u8111\u80cc\u5185\u4fa7\u6838" removes a region from the earlier selection.
      state$intent$tissue <- setdiff(value("tissue"), fresh$regions$label)
      state$intent$regions <- NULL
      state$origin$tissue <- "user"
    } else if (!nzchar(intent$region) && !written_regions && !is.null(value("tissue"))) {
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
    widen <- nzchar(intent$sample_type) && nzchar(askOr(value("sample_type"), "")) && askAddsTo(question)
    if (widen) {
      # "this time include the primary tumors as well": the written type joins the earlier one.
      state$intent$sample_include <- union(value("sample_type"), state$intent$sample_include)
      state$intent$sample_union <- TRUE
      state$intent$sample_text <- ""
    }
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
  message(if (lang == "zh") "\u8fd9\u7c7b\u8ba1\u5212\u6682\u4e0d\u652f\u6301\u7528\u6587\u5b57\u4fee\u6539\uff0c\u53ef\u4ee5\u76f4\u63a5\u63d0\u4e00\u4e2a\u65b0\u95ee\u9898\u3002" else
    "This plan cannot be refined in words yet; ask a new question instead.")
  askDone()
}
