exprXenaDataset <- "EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena"
exprXenaHost <- "https://pancanatlas.xenahubs.net"
exprXenaUnit <- "log2(norm_value + 1)"

exprXenaSource <- function(study) {
  data.frame(
    atlas = "tcga",
    release = "TCGA Pan-Cancer Atlas (UCSC Xena, 2016-12-29)",
    unit = exprXenaUnit,
    url = contextQueryURL("https://xenabrowser.net/datapages/",
                          c(dataset = exprXenaDataset, host = exprXenaHost)),
    dataset = exprXenaDataset,
    study = if (is.null(study)) "All available cancer types" else toString(toupper(study))
  )
}

exprXenaRequest <- function(query, ..., host = exprXenaHost) {
  arguments <- vapply(list(...), function(value) {
    as.character(jsonlite::toJSON(value, auto_unbox = TRUE))
  }, character(1L))
  body <- paste0("(", query, " ", paste(arguments, collapse = " "), ")")
  handle <- curl::new_handle(connecttimeout = 5, timeout = 45, postfields = body,
                             accept_encoding = "")
  curl::handle_setheaders(handle, "Content-Type" = "text/plain", Accept = "application/json")
  response <- curl::curl_fetch_memory(paste0(host, "/data/"), handle = handle)
  if (response$status_code != 200L) return(contextJsonResponse(response))
  jsonlite::fromJSON(rawToChar(response$content), simplifyMatrix = FALSE)
}

exprXenaFetch <- function(dataset, samples, fields, host = exprXenaHost) {
  query <- '(fn [dataset samples fields]
    (fetch [{:table dataset :columns fields :samples samples}]))'
  values <- exprXenaRequest(query, dataset, I(samples), I(fields), host = host)
  if (!is.list(values) || length(values) != length(fields) ||
      any(lengths(values) != length(samples))) {
    stop("Xena returned a matrix with unexpected dimensions.", call. = FALSE)
  }
  values
}

exprXenaCategories <- function(dataset, samples, fields) {
  # Categorical values in Xena are zero-based indices into these code lists.
  query <- '(fn [dataset fields]
    (query {:select [:P.name [#sql/call [:group_concat :value :order :ordering
                                       :separator #sql/call [:chr 9]] :code]]
            :from [[{:select [:field.id :field.name]
                     :from [:field]
                     :join [{:table [[[:name :varchar fields]] :T]} [:= :T.name :field.name]]
                     :where [:= :dataset_id {:select [:id] :from [:dataset]
                                             :where [:= :name dataset]}]} :P]]
            :left-join [:code [:= :P.id :field_id]]
            :group-by [:P.id]}))'
  codes <- exprXenaRequest(query, dataset, I(fields))
  if (!is.data.frame(codes) || !all(fields %in% codes$name)) {
    stop("Xena sample annotation fields are unavailable.", call. = FALSE)
  }
  labels <- strsplit(codes$code[match(fields, codes$name)], "\t", fixed = TRUE)
  values <- exprXenaFetch(dataset, samples, fields)
  Map(function(index, level) level[suppressWarnings(as.integer(index)) + 1L], values, labels)
}

exprXenaSampleIds <- function(dataset, host = exprXenaHost) {
  query <- '(fn [dataset]
      (map :value
        (query {:select [:value] :from [:dataset]
                :join [:field [:= :dataset.id :dataset_id] :code [:= :field.id :field_id]]
                :where [:and [:= :dataset.name dataset] [:= :field.name "sampleID"]]})))'
  samples <- exprXenaRequest(query, dataset, host = host)
  if (!is.character(samples) || !length(samples) || anyNA(samples) || anyDuplicated(samples)) {
    stop("The Xena expression sample list is unavailable.", call. = FALSE)
  }
  samples
}

exprXenaSamples <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    samples <- exprXenaSampleIds(exprXenaDataset)
    phenotype <- exprXenaCategories("TCGA_phenotype_denseDataOnlyDownload.tsv", samples,
                                    c("_primary_disease", "sample_type"))
    cancer <- exprXenaCategories("Survival_SupplementalTable_S1_20171025_xena_sp", samples,
                                 "cancer type abbreviation")[[1L]]
    disease <- phenotype[[1L]]
    # The survival table omits some expression samples. Use the cancer code
    # only when the phenotype disease maps uniquely in the shared samples.
    paired <- unique(data.frame(disease = disease, cancer = cancer))
    paired <- paired[stats::complete.cases(paired), , drop = FALSE]
    shared <- !duplicated(paired$disease) & !duplicated(paired$disease, fromLast = TRUE)
    paired <- paired[shared, , drop = FALSE]
    missing <- is.na(cancer)
    cancer[missing] <- paired$cancer[match(disease[missing], paired$disease)]
    cache <<- data.frame(sample_id = samples, cancer = cancer, sample_type = phenotype[[2L]],
                         donor = substr(samples, 1L, 12L))
    cache
  }
})

exprXenaSymbols <- function(ids) {
  keys <- exprGeneKey(ids)
  for (pattern in c("^[0-9]+$", "^ENSG[0-9]+$")) {
    rows <- which(grepl(pattern, keys))
    if (!length(rows)) next
    mapped <- transId(unique(keys[rows]), transTo = "symbol", org = "hs",
                       unique = TRUE, keepNA = TRUE)
    resolved <- match(keys[rows], exprGeneKey(mapped$input_id))
    keys[rows] <- toupper(mapped$symbol[resolved])
  }
  keys
}

exprXenaScope <- function(study) {
  samples <- exprXenaSamples()
  cancers <- sort(unique(samples$cancer[!is.na(samples$cancer)]))
  if (!is.null(study)) {
    selected <- unique(toupper(study))
    unknown <- setdiff(selected, cancers)
    if (length(unknown)) {
      stop("Cancer codes absent from this Xena dataset: ", toString(unknown), call. = FALSE)
    }
    cancers <- selected
    samples <- samples[samples$cancer %in% cancers, , drop = FALSE]
  }
  list(cancers = cancers, samples = samples)
}

exprXenaApply <- function(ids, sample_ids, summarize) {
  symbols <- exprXenaSymbols(ids)
  genes <- unique(symbols[!is.na(symbols) & nzchar(symbols)])
  if (!length(genes)) return(NULL)
  batches <- split(genes, (seq_along(genes) - 1L) %/% 12L)
  results <- lapply(batches, function(group) {
    values <- exprXenaFetch(exprXenaDataset, sample_ids, group)
    lapply(which(symbols %in% group), function(i) {
      expression <- suppressWarnings(as.numeric(values[[match(symbols[i], group)]]))
      summarize(i, symbols[i], expression)
    })
  })
  do.call(c, results)
}

exprXena <- function(ids, study) {
  samples <- exprXenaScope(study)$samples
  results <- exprXenaApply(ids, samples$sample_id, function(i, gene, expression) {
    summary <- exprSummary(expression, samples$cancer, samples$donor, i, ids[i], gene,
                           exprXenaUnit, sample_types = samples$sample_type)
    list(data = summary, contrast = exprXenaContrast(expression, samples, i, ids[i], gene, summary))
  })
  data <- dplyr::bind_rows(lapply(results, "[[", "data"))
  contrast <- dplyr::bind_rows(c(list(exprEmptyContrast()), lapply(results, "[[", "contrast")))
  if (nrow(data)) data <- data[order(data$input_row), , drop = FALSE]
  list(data = data,
       contrast = contrast[order(contrast$input_row), , drop = FALSE])
}

exprEmptyContrast <- function(toil = FALSE) {
  table <- data.frame(input_row = integer(), input_id = character(), gene = character(), cancer = character(),
                      tumor_median = numeric(), normal_median = numeric(), delta = numeric(),
                      tumor_donors = integer(), normal_donors = integer(), paired_donors = integer(),
                      paired_delta = numeric(), unit = character(), status = character(),
                      paired_status = character(), opposite_direction = logical())
  if (toil) {
    table$gtex_tissue <- table$gtex_status <- table$direction <- table$atlas <- character()
    table$gtex_donors <- table$comparisons <- integer()
    table$gtex_median <- table$gtex_delta <- numeric()
  }
  table
}

exprXenaContrast <- function(expression, samples, row, id, gene, summary,
                             unit = exprXenaUnit, cancers = NULL) {
  if (!nrow(summary)) return(exprEmptyContrast())
  usable <- is.finite(expression) & !is.na(samples$donor) & nzchar(samples$donor)
  primary <- which(usable & samples$sample_type %in% "Primary Tumor")
  solid_normal <- which(usable & samples$sample_type %in% "Solid Tissue Normal")
  tumors <- split(primary, samples$cancer[primary])
  normals <- split(solid_normal, samples$cancer[solid_normal])
  if (is.null(cancers)) cancers <- sort(unique(samples$cancer[!is.na(samples$cancer)]))
  dplyr::bind_rows(lapply(cancers, function(cancer) {
    tumor <- exprDonorMedians(expression, samples$donor, tumors[[cancer]])
    normal <- exprDonorMedians(expression, samples$donor, normals[[cancer]])
    paired <- intersect(names(tumor), names(normal))
    comparison <- if (!length(tumor) && !length(normal)) {
      "no_primary_or_normal"
    } else if (!length(tumor)) {
      "no_primary_tumor"
    } else if (!length(normal)) {
      "no_normal"
    } else if (min(length(tumor), length(normal)) < 10L) {
      "few_donors"
    } else {
      "available"
    }
    tumor_median <- unname(stats::median(tumor))
    normal_median <- unname(stats::median(normal))
    delta <- tumor_median - normal_median
    paired_delta <- unname(stats::median(tumor[paired] - normal[paired]))
    data.frame(input_row = row, input_id = id, gene = gene, cancer = cancer,
               tumor_median = tumor_median, normal_median = normal_median,
               delta = delta, tumor_donors = length(tumor),
               normal_donors = length(normal), paired_donors = length(paired),
               paired_delta = paired_delta,
               unit = unit, status = comparison,
               paired_status = if (!length(paired)) "no_pairs" else
                 if (length(paired) < 10L) "few_pairs" else "available",
               opposite_direction = sign(delta) * sign(paired_delta) < 0)
  }))
}

exprDonorMedians <- function(expression, donors, rows) {
  by_donor <- split(expression[rows], donors[rows])
  vapply(by_donor, stats::median, numeric(1))
}
