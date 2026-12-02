pubmedQuestionPlan <- function(question, previous) {
  if (!is.character(question) || length(question) != 1L || is.na(question) ||
      !nzchar(trimws(question)) || nchar(question) > 2000L) {
    stop("'question' must be one nonempty question of up to 2,000 characters.", call. = FALSE)
  }
  dictionary <- pubmedQuestionTerms()
  rules <- do.call(c, unname(dictionary))
  families <- stats::setNames(rep(names(dictionary), lengths(dictionary)), names(rules))
  if (!is.null(previous)) {
    previous <- pubmedValidatePlan(previous)
    if (any(!unlist(previous$concepts) %in% names(rules))) {
      message("Start a new question to use the current set of supported topics.")
      return(NULL)
    }
  }
  question <- trimws(question)
  reviews <- paste0(
    "原始研究|原创研究|排除综述和荟萃分析|排除综述|不要综述|不含综述|",
    "\\b(?:original|primary) (?:research|studies|articles)\\b|",
    "\\b(?:exclude|no|without) reviews(?: and meta-analyses)?\\b"
  )
  exclude_reviews <- grepl(reviews, question, ignore.case = TRUE, perl = TRUE)
  context <- gsub(reviews, " ", question, ignore.case = TRUE, perl = TRUE)
  remaining <- context
  matches <- list()
  # Earlier, more specific terms claim their spans before shorter terms.
  for (term in names(rules)) {
    pattern <- paste0("(?<![A-Za-z0-9_-])(?:", rules[[term]], ")(?![A-Za-z0-9_-])")
    locations <- stringi::stri_locate_all_regex(remaining, pattern, omit_no_match = TRUE,
                                                case_insensitive = TRUE)[[1L]]
    if (nrow(locations)) {
      matches[[term]] <- data.frame(term = term, start = locations[, 1L], end = locations[, 2L])
      for (i in seq_len(nrow(locations))) {
        substr(remaining, locations[i, 1L], locations[i, 2L]) <-
          strrep(" ", locations[i, 2L] - locations[i, 1L] + 1L)
      }
    }
  }

  concepts <- list()
  if (length(matches)) {
    matches <- do.call(rbind, matches)
    matches <- matches[order(matches$start), ]
    group <- 1L
    concepts <- list(matches$term[1L])
    for (i in seq_len(nrow(matches) - 1L)) {
      after <- matches$end[i] + 1L
      before <- matches$start[i + 1L] - 1L
      separator <- if (after <= before) trimws(substr(remaining, after, before)) else ""
      if (tolower(separator) %in% c("or", "或", "或者")) {
        concepts[[group]] <- unique(c(concepts[[group]], matches$term[i + 1L]))
        substr(remaining, after, before) <- strrep(" ", before - after + 1L)
      } else {
        group <- group + 1L
        concepts[[group]] <- matches$term[i + 1L]
      }
    }
  }

  ignore <- paste0(
    "\\b(?:find|search|show|look|for|me|only|focus|just|any|is|are|there|the|a|an|studies|study|",
    "papers|publications|articles|research|literature|evidence|of|about|on|with|in|to|from|genes?|",
    "related|associated|association|between)\\b|",
    "请|帮我|我想|查询|查找|查|找|只看|只查|只|看|关注|有没有|是否|相关|关联|有关|关系|关于|",
    "文章|文献|研究|基因|涉及|中的|中|的|在"
  )
  remaining <- gsub(ignore, " ", remaining, ignore.case = TRUE, perl = TRUE)
  remaining <- gsub("[[:space:]。！？；：.!?;:]+", " ", remaining, perl = TRUE)
  joiners <- "\\b(?:and|or)\\b|以及|或者|与|和|及|或|[、,，]"
  separator <- paste0("(?:\\s*(?:", joiners, ")\\s*)+")
  edges <- paste0("^", separator, "|", separator, "$")
  remaining <- trimws(gsub(edges, "", remaining, ignore.case = TRUE, perl = TRUE))
  gene <- previous$gene
  if (nzchar(remaining)) {
    candidates <- trimws(strsplit(remaining, paste0("(?i)", separator), perl = TRUE)[[1L]])
    labelled <- grepl("(?:\\bgenes?|基因)\\s*[:：]", question, ignore.case = TRUE, perl = TRUE)
    valid_symbols <- grepl("^[A-Za-z][A-Za-z0-9_-]{1,39}$", candidates)
    recognizable <- labelled | grepl("^[A-Z0-9_-]+$|[0-9]|[a-z][A-Z]", candidates)
    if (any(unlist(concepts, use.names = FALSE) %in% c("mouse", "rat")) ||
        any(unlist(previous$concepts, use.names = FALSE) %in% c("mouse", "rat"))) {
      recognizable <- recognizable | grepl("^[A-Z][a-z]{1,4}$", candidates)
    }
    if (!all(valid_symbols & recognizable)) {
      illustrative <- 'getPubmed("Spp1", c("mouse", "brain", "myelin"), num = 10)'
      message("Could not interpret the full question locally. Use gene symbols and supported topics, ",
              "or enter your own search terms with ", illustrative, ".")
      return(NULL)
    }
    gene <- candidates[!duplicated(tolower(candidates))]
  }
  if (!length(gene)) {
    message("Include at least one gene symbol in your question, such as Spp1 or TP53.")
    return(NULL)
  }

  if (!is.null(previous) && all(tolower(gene) %in% tolower(previous$gene))) {
    gene <- previous$gene[match(tolower(gene), tolower(previous$gene))]
    chosen <- families[unlist(concepts, use.names = FALSE)]
    retained <- vapply(previous$concepts, function(group) {
      !any(families[group] %in% chosen)
    }, logical(1L))
    concepts <- c(previous$concepts[retained], concepts)
    exclude_reviews <- exclude_reviews || previous$exclude_reviews
  }
  pubmedValidatePlan(list(gene = gene, concepts = unique(concepts),
                          exclude_reviews = exclude_reviews, notes = character()))
}

pubmedQuestionTerms <- function() {
  list(
    species = c(mouse = "小鼠|鼠源|mouse|mice|murine|mus musculus",
                rat = "大鼠|rats?|rattus norvegicus",
                human = "人类|人源|human(?:s)?|homo sapiens",
                zebrafish = "斑马鱼|zebrafish"),
    disease = c(glioblastoma = "胶质母细胞瘤|glioblastoma",
                "breast cancer" = "乳腺癌|breast cancer",
                "lung cancer" = "肺癌|lung cancer",
                "multiple sclerosis" = "多发性硬化|multiple sclerosis",
                cancer = "癌症|肿瘤|cancers?|tumou?rs?",
                disease = "疾病|diseases?"),
    tissue = c(brain = "大脑|脑组织|脑|brain|cerebral",
               hippocampus = "海马|hippocamp(?:us|al)",
               lung = "肺组织|肺|lungs?",
               liver = "肝组织|肝脏|肝|liver",
               blood = "外周血|血液|blood"),
    myelin = c(remyelination = "再髓鞘化|重髓鞘化|remyelination",
               demyelination = "脱髓鞘|demyelination",
               myelination = "髓鞘形成|髓鞘化|myelination|myelin formation",
               myelin = "髓鞘|myelin(?: sheath)?"),
    cells = c("oligodendrocyte precursor cell" = "少突胶质前体细胞|oligodendrocyte precursor cells?",
              oligodendrocyte = "少突胶质细胞|oligodendrocytes?",
              microglia = "小胶质细胞|microglia",
              astrocyte = "星形胶质细胞|astrocytes?",
              neuron = "神经元|neurons?"),
    method = c("gene expression" = "基因表达|表达|gene expression|expression"),
    model = c(organoid = "类器官|organoids?",
              "single-cell" = "单细胞|single[- ]cell",
              "spatial transcriptomics" = "空间转录组|spatial transcriptomics",
              "stem cell" = "干细胞|stem cells?",
              "cell line" = "细胞系|cell lines?",
              "in vitro" = "体外|in vitro",
              "in vivo" = "体内|in vivo")
  )
}
pubmedValidatePlan <- function(plan) {
  if (!is.list(plan) || !is.character(plan$gene) || !length(plan$gene) ||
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
