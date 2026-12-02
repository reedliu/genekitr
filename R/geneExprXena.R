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

exprXenaRequest <- function(query, ...) {
  arguments <- vapply(list(...), function(value) {
    as.character(jsonlite::toJSON(value, auto_unbox = TRUE))
  }, character(1L))
  body <- paste0("(", query, " ", paste(arguments, collapse = " "), ")")
  handle <- curl::new_handle(connecttimeout = 5, timeout = 45, postfields = body,
                             accept_encoding = "")
  curl::handle_setheaders(handle, "Content-Type" = "text/plain", Accept = "application/json")
  response <- curl::curl_fetch_memory(paste0(exprXenaHost, "/data/"), handle = handle)
  if (response$status_code != 200L) return(contextJsonResponse(response))
  jsonlite::fromJSON(rawToChar(response$content), simplifyMatrix = FALSE)
}

exprXenaFetch <- function(dataset, samples, fields) {
  query <- '(fn [dataset samples fields]
    (fetch [{:table dataset :columns fields :samples samples}]))'
  values <- exprXenaRequest(query, dataset, I(samples), I(fields))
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

exprXenaSamples <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    query <- '(fn [dataset]
      (map :value
        (query {:select [:value] :from [:dataset]
                :join [:field [:= :dataset.id :dataset_id] :code [:= :field.id :field_id]]
                :where [:and [:= :dataset.name dataset] [:= :field.name "sampleID"]]})))'
    samples <- exprXenaRequest(query, exprXenaDataset)
    if (!is.character(samples) || !length(samples) || anyNA(samples) || anyDuplicated(samples)) {
      stop("The Xena expression sample list is unavailable.", call. = FALSE)
    }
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

exprXena <- function(ids, study) {
  symbols <- exprXenaSymbols(ids)
  genes <- unique(symbols[!is.na(symbols) & nzchar(symbols)])
  if (!length(genes)) return(NULL)
  samples <- exprXenaSamples()
  if (!is.null(study)) {
    cancer <- unique(toupper(study))
    unknown <- setdiff(cancer, samples$cancer)
    if (length(unknown)) {
      stop("Cancer codes absent from this Xena dataset: ", toString(unknown), call. = FALSE)
    }
    samples <- samples[samples$cancer %in% cancer, , drop = FALSE]
  }
  batches <- split(genes, (seq_along(genes) - 1L) %/% 12L)
  summaries <- lapply(batches, function(group) {
    values <- exprXenaFetch(exprXenaDataset, samples$sample_id, group)
    dplyr::bind_rows(lapply(which(symbols %in% group), function(i) {
      values_for_gene <- suppressWarnings(as.numeric(values[[match(symbols[i], group)]]))
      exprSummary(values_for_gene, samples$cancer, samples$donor, i, ids[i], symbols[i],
                  exprXenaUnit, sample_types = samples$sample_type)
    }))
  })
  result <- dplyr::bind_rows(summaries)
  if (nrow(result)) result[order(result$input_row), , drop = FALSE] else result
}
