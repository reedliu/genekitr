contextJson <- function(url, query = NULL, timeout = 20) {
  handle <- curl::new_handle(connecttimeout = 5, timeout = timeout)
  url <- contextQueryURL(url, query)
  contextJsonResponse(curl::curl_fetch_memory(url, handle = handle))
}

contextQueryURL <- function(url, query) {
  if (length(query)) {
    encoded <- vapply(query, utils::URLencode, character(1L), reserved = TRUE)
    url <- paste0(url, "?", paste(names(encoded), encoded, sep = "=", collapse = "&"))
  }
  url
}

contextJsonResponse <- function(response) {
  if (response$status_code == 404L) return(NULL)
  if (response$status_code != 200L) {
    stop("The public API returned HTTP ", response$status_code, ".", call. = FALSE)
  }
  jsonlite::fromJSON(rawToChar(response$content))
}

contextGtexGene <- function(gene_id) {
  gene_id <- sub("^(ENSG[0-9]+)\\.[0-9]+$", "\\1", gene_id)
  response <- contextJson("https://gtexportal.org/api/v2/reference/gene",
                          c(geneId = gene_id, gencodeVersion = "v26",
                            genomeBuild = "GRCh38/hg38"))
  rows <- response$data
  if (!is.data.frame(rows) || !nrow(rows)) return(NULL)
  if (nrow(rows) != 1L) stop("GTEx returned more than one gene for this identifier.")
  rows
}

contextAtlases <- function(ids, plan, org, study, tissue, cell) {
  by_atlas <- stats::setNames(Map(function(label, provider) {
    legacy <- org == "human" &&
      ((label == "gtex" && is.null(tissue)) || (label == "immune" && is.null(cell)) ||
       (label == "tcga" && isExprPortalStudy(study)))
    tryCatch({
      if (legacy) return(lapply(ids, contextAtlas, atlas = label, study = study))
      contextExpression(ids, label, provider, org,
        study = if (provider %in% c("tcga", "toil", "mouse_tumor")) study,
        tissue = if (label %in% plan$tissue_atlases) tissue,
        cell = if (label %in% plan$cell_atlases) cell)
    }, error = function(e) {
      source <- exprSource(provider, study)
      rep(list(list(source = label, dataset = source$release, url = source$url, unit = source$unit,
                    status = "unavailable", message = conditionMessage(e))), length(ids))
    })
  }, plan$atlas, plan$providers), plan$atlas)
  lapply(seq_along(ids), function(i) lapply(by_atlas, "[[", i))
}

contextExpression <- function(ids, atlas, provider, org, study, tissue, cell) {
  if (!length(ids)) return(list())
  lookup <- exprLookup(ids, atlas, study, tissue, org, "full", cell, with_status = TRUE)
  source <- lookup$sources
  status <- lookup$status
  lapply(seq_along(ids), function(i) {
    result <- list(source = atlas, dataset = source$release, url = source$url, unit = source$unit,
                   retrieved = format(Sys.time(), tz = "UTC", usetz = TRUE), status = status$status[i])
    if (identical(result$status, "available")) {
      rows <- lookup$rows[lookup$rows$input_row == i, , drop = FALSE]
      result$data <- exprResultTable(exprProfileTable(rows, provider, full = TRUE), FALSE)
      rownames(result$data) <- NULL
      result$gene <- unique(result$data$gene)
    }
    if (identical(result$status, "unavailable")) result$message <- status$message[i]
    result
  })
}

contextAtlas <- function(gene_id, atlas, study) {
  result <- list(source = atlas, retrieved = format(Sys.time(), tz = "UTC", usetz = TRUE),
                 status = "not_found")
  tryCatch({
    switch(atlas,
      gtex = {
        path <- contextGtexCachePath(gene_id)
        cached <- readContextGtexCache(path)
        if (!is.null(cached)) return(cached)
        result$dataset <- "GTEx v8"
        result$url <- "https://gtexportal.org/home/"
        gene <- contextGtexGene(gene_id)
        if (is.null(gene)) return(result)
        result$gene <- gene$geneSymbol
        result$ensembl <- gene$gencodeId
        result$unit <- "TPM"
        response <- contextJson("https://gtexportal.org/api/v2/expression/medianGeneExpression",
                                c(gencodeId = gene$gencodeId, datasetId = "gtex_v8"))
        if (!is.null(response$paging_info$numberOfPages) &&
            response$paging_info$numberOfPages > 1L) stop("GTEx returned a paged tissue result.")
        data <- response$data
        if (is.data.frame(data) && nrow(data)) {
          result$data <- data.frame(tissue = data$tissueSiteDetailId, median_tpm = data$median,
                                    ontology_id = data$ontologyId)
          result$status <- "available"
          writeContextGtexCache(path, result)
        }
      },
      tcga = {
        result$dataset <- study
        result$url <- paste0("https://www.cbioportal.org/study/summary?id=", study)
        result$profile <- paste0(study, "_rna_seq_v2_mrna")
        result$unit <- "Batch-normalized RNASeqV2 RSEM"
        base <- "https://www.cbioportal.org/api/"
        if (grepl("^ENSG[0-9]+(?:\\.[0-9]+)?$", gene_id, perl = TRUE)) {
          gene <- contextGtexGene(gene_id)
          if (is.null(gene)) return(result)
          gene_id <- gene$geneSymbol
        }
        id_type <- if (grepl("^[0-9]+$", gene_id)) "ENTREZ_GENE_ID" else "HUGO_GENE_SYMBOL"
        gene <- contextJson(paste0(base, "genes/", utils::URLencode(gene_id, reserved = TRUE)),
                            c(geneIdType = id_type))
        if (is.null(gene)) return(result)
        result$gene <- gene$hugoGeneSymbol
        result$entrez <- gene$entrezGeneId
        data <- contextJson(paste0(base, "molecular-profiles/", result$profile, "/molecular-data"),
                            c(sampleListId = result$profile, entrezGeneId = gene$entrezGeneId))
        if (is.null(data)) stop("This TCGA study has no supported RNASeqV2 RSEM profile.")
        if (is.data.frame(data) && nrow(data)) {
          values <- data$value[is.finite(data$value)]
          result$data <- data.frame(sample_id = data$sampleId, patient_id = data$patientId,
                                    expression = data$value)
          result$summary <- data.frame(samples = length(values),
                                       patients = length(unique(data$patientId[is.finite(data$value)])),
                                       median = if (length(values)) stats::median(values) else NA_real_)
        }
      },
      immune = {
        result$dataset <- "Human Protein Atlas Blood Atlas"
        result$url <- "https://www.proteinatlas.org/humanproteome/immune+cell"
        ensembl <- sub("^(ENSG[0-9]+)\\.[0-9]+$", "\\1", gene_id)
        if (!grepl("^ENSG[0-9]+$", ensembl)) {
          gene <- contextGtexGene(gene_id)
          if (is.null(gene)) return(result)
          ensembl <- sub("\\.[0-9]+$", "", gene$gencodeId)
        }
        data <- contextJson(paste0("https://www.proteinatlas.org/", ensembl, ".json"))
        if (is.null(data)) return(result)
        result$gene <- data$Gene
        result$ensembl <- ensembl
        result$unit <- "nTPM"
        level <- data[["RNA blood cell specificity"]]
        distribution <- data[["RNA blood cell distribution"]]
        if (!is.null(level) && !is.null(distribution)) {
          result$summary <- data.frame(specificity = level, distribution = distribution)
        }
        enriched <- unlist(data[["RNA blood cell specific nTPM"]])
        if (length(enriched)) {
          result$data <- data.frame(cell_type = names(enriched), ntpm = as.numeric(enriched))
        }
      }
    )
    if (!is.null(result$data) || !is.null(result$summary)) result$status <- "available"
    result
  }, error = function(e) {
    result$status <- "unavailable"
    result$message <- conditionMessage(e)
    result
  })
}
