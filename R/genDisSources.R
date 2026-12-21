disSources <- function() list(opentargets = disOpenTargets, clingen = disClinGen)

# Readers return the same evidence columns keyed by human Ensembl gene and
# disease ID. genDis() adds the resource name and combines their results.
disOpenTargets <- local({
  records <- NULL
  function() {
    if (!is.null(records)) return(records)
    if (!requireNamespace("duckdb", quietly = TRUE)) {
      stop("Install the optional Parquet reader with install.packages(\"duckdb\") to use genDis().",
           call. = FALSE)
    }
    release <- "26.09"
    url <- paste0("https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/", release,
                  "/output/evidence_gene_burden/",
                  "part-00000-e194df45-8c97-44bb-9d85-55beb0cf0944-c000.zstd.parquet")
    checksum <- "3850d85c0dfebd002c7ddd1b2f243ac1909924268693da66e1092e29d122554f"
    filename <- paste0("opentargets-", release, ".parquet")
    mirror <- paste0("https://github.com/reedliu/genekitr/releases/download/opentargets-",
                     release, "/", filename)
    path <- disSnapshot(c(url, mirror), checksum, filename)
    db <- suppressMessages(DBI::dbConnect(duckdb::duckdb()))
    on.exit(DBI::dbDisconnect(db, shutdown = TRUE), add = TRUE)
    query <- paste(
      "SELECT targetId AS ensembl, diseaseFromSource AS disease, diseaseId AS disease_id,",
      "projectId AS study, statisticalMethod AS variant_set, CAST(studyCases AS DOUBLE) AS cases,",
      "coalesce(oddsRatio, beta) AS effect,",
      "CASE WHEN oddsRatio IS NOT NULL THEN 'OR' WHEN beta IS NOT NULL THEN 'beta' END AS effect_type,",
      "pValueMantissa AS p_mantissa, CAST(pValueExponent AS INTEGER) AS p_exponent,",
      "cohortId AS cohort, ancestry, CAST(studySampleSize AS DOUBLE) AS sample_size,",
      "CAST(studyCasesWithQualifyingVariants AS DOUBLE) AS carrier_cases,",
      "coalesce(oddsRatioConfidenceIntervalLower, betaConfidenceIntervalLower) AS ci_lower,",
      "coalesce(oddsRatioConfidenceIntervalUpper, betaConfidenceIntervalUpper) AS ci_upper,",
      "diseaseFromSourceId AS original_disease_id, statisticalMethodOverview AS method,",
      "array_to_string(literature, '; ') AS pmid, id AS record_id",
      "FROM read_parquet(?)"
    )
    data <- DBI::dbGetQuery(db, query, params = list(path))
    data$p <- paste0(format(data$p_mantissa, digits = 15, trim = TRUE, scientific = FALSE), "e", data$p_exponent)
    data$evidence_type <- "gene_burden"
    data$evidence_url <- paste0("https://platform.opentargets.org/evidence/",
                               data$ensembl, "/", data$disease_id)
    attr(data, "provenance") <- list(source = "Open Targets Platform", release = release,
                                      dataset = "evidence_gene_burden", url = url,
                                      mirror_url = mirror, sha256 = checksum)
    records <<- data
    records
  }
})

disSnapshot <- function(urls, checksum, filename) {
  directory <- file.path(tools::R_user_dir("genekitr", "cache"), "disease")
  valid <- function(path) {
    file.exists(path) && identical(digest::digest(file = path, algo = "sha256"), checksum)
  }
  path <- file.path(directory, filename)
  if (valid(path)) return(path)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(directory)) {
    stop("Could not create the gene-disease cache at ", directory, ".", call. = FALSE)
  }
  temporary <- tempfile(tmpdir = directory)
  on.exit(unlink(temporary))
  message("Downloading the Open Targets gene-disease snapshot (about 4 MB) for the first query.")
  failures <- character()
  pending <- urls
  for (attempt in seq_len(2L)) {
    retry <- character()
    for (url in pending) {
      if (valid(path)) return(path)
      unlink(temporary)
      handle <- curl::new_handle(connecttimeout = 8, timeout = 25, followlocation = TRUE)
      result <- tryCatch(curl::curl_fetch_disk(url, temporary, handle), error = identity)
      if (!inherits(result, "error") && result$status_code == 200L && valid(temporary)) {
        if (valid(path) || file.rename(temporary, path) || valid(path)) return(path)
        stop("Could not save the gene-disease snapshot to ", path, ".", call. = FALSE)
      }
      host <- sub("^https?://([^/]+).*", "\\1", url)
      if (inherits(result, "error")) {
        failures <- c(failures, paste0(host, " (", conditionMessage(result), ")"))
        retry <- c(retry, url)
      } else if (result$status_code == 200L) {
        failures <- c(failures, paste0(host, " (SHA-256 checksum mismatch)"))
      } else {
        failures <- c(failures, paste0(host, " (HTTP ", result$status_code, ")"))
        if (result$status_code %in% c(408L, 429L, 500L, 502L, 503L, 504L)) retry <- c(retry, url)
      }
    }
    pending <- retry
    if (!length(pending)) break
    if (attempt == 1L) message("Retrying the Open Targets gene-disease download.")
  }
  if (valid(path)) return(path)
  stop("Could not download the Open Targets gene-disease snapshot. ",
       paste(unique(failures), collapse = "; "), ".\n",
       "Download the file from ", utils::tail(urls, 1L), "\n",
       "Save it at ", path, " and rerun genDis().",
       call. = FALSE)
}

disReviewRecords <- function(x, quality) {
  reason <- rep(NA_character_, nrow(x))
  if (!nrow(x)) return(reason)
  clinical <- x$source == "clingen"
  key <- function(value) !is.na(value) & nzchar(value)
  valid <- key(x$disease_id) & key(x$disease) & key(x$record_id)
  burden_rows <- x$source == "opentargets"
  p <- suppressWarnings(log10(x$p_mantissa)) + x$p_exponent
  valid[burden_rows] <- valid[burden_rows] & is.finite(p[burden_rows]) & p[burden_rows] <= 0
  if (any(clinical)) {
    valid[clinical] <- valid[clinical] & key(x$study[clinical]) &
      grepl("^https://search[.]clinicalgenome[.]org/kb/gene-validity/", x$evidence_url[clinical]) &
      grepl("^MONDO_[0-9]+$", x$disease_id[clinical]) & key(x$classification[clinical])
  }
  reason[!valid] <- "incomplete_source_record"
  # The adapter contract keeps original assertion IDs and all reported fields.
  # A different variant mask, cohort, disease ID or expert panel stays visible.
  reason[valid & duplicated(x)] <- "duplicate_record"
  if (quality == "high" && any(clinical)) {
    supported <- x$classification %in% c("Definitive", "Strong")
    reason[clinical & !supported & is.na(reason)] <- "below_clingen_threshold"
  }
  reason
}
