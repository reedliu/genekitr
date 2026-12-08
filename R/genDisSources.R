disSources <- function() list(opentargets = disOpenTargets)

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
    path <- disSnapshot(url, checksum, paste0("opentargets-", release, ".parquet"))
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
    data$evidence_url <- paste0("https://platform.opentargets.org/evidence/",
                               data$ensembl, "/", data$disease_id)
    attr(data, "provenance") <- list(source = "Open Targets Platform", release = release,
                                      dataset = "evidence_gene_burden", url = url, sha256 = checksum)
    records <<- data
    records
  }
})

disSnapshot <- function(url, checksum, filename) {
  directory <- file.path(tools::R_user_dir("genekitr", "cache"), "disease")
  valid <- function(path) {
    file.exists(path) && identical(digest::digest(file = path, algo = "sha256"), checksum)
  }
  path <- file.path(directory, filename)
  if (valid(path)) return(path)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(tmpdir = directory)
  on.exit(unlink(temporary))
  message("Downloading the Open Targets gene-disease snapshot (about 4 MB) for the first query.")
  curl::curl_download(url, temporary, quiet = !interactive(),
                      handle = curl::new_handle(connecttimeout = 10, timeout = 90))
  if (!valid(temporary)) stop("The gene-disease snapshot did not match its SHA-256 checksum.", call. = FALSE)
  if (valid(path)) return(path)
  if (!file.rename(temporary, path) && !valid(path)) {
    stop("Could not save the gene-disease snapshot to ", directory, ".", call. = FALSE)
  }
  path
}
