# ClinGen returns HGNC identifiers. genDis() joins them to the query's
# Ensembl identifiers using the same human annotation as genInfo().
disClinGen <- local({
  records <- NULL
  function() {
    if (!is.null(records)) return(records)
    url <- "https://search.clinicalgenome.org/kb/gene-validity/download"
    directory <- file.path(tools::R_user_dir("genekitr", "cache"), "disease")
    path <- file.path(directory, "clingen-gene-validity.csv")
    read <- function(file) {
      if (!file.exists(file)) return(NULL)
      tryCatch(disReadClinGen(file, url), error = function(e) NULL)
    }
    cached <- read(path)
    fresh <- !is.null(cached) && difftime(Sys.time(), file.info(path)$mtime, units = "days") < 7
    if (fresh) {
      records <<- cached
      return(records)
    }
    dir.create(directory, showWarnings = FALSE, recursive = TRUE)
    temporary <- tempfile(tmpdir = directory)
    on.exit(unlink(temporary), add = TRUE)
    message("Downloading ClinGen gene-disease validity curations.")
    downloaded <- tryCatch({
      response <- curl::curl_fetch_disk(url, temporary,
        curl::new_handle(connecttimeout = 8, timeout = 25, followlocation = TRUE))
      if (response$status_code != 200L) stop("HTTP ", response$status_code)
      disReadClinGen(temporary, url)
    }, error = identity)
    if (inherits(downloaded, "error")) {
      if (is.null(cached)) {
        stop("Could not retrieve ClinGen curations. ", conditionMessage(downloaded), call. = FALSE)
      }
      warning("Using cached ClinGen curations. ", conditionMessage(downloaded), call. = FALSE)
      downloaded <- cached
    } else if (!file.rename(temporary, path)) {
      warning("The ClinGen download could not be saved to the local cache.", call. = FALSE)
    }
    records <<- downloaded
    records
  }
})

disReadClinGen <- function(path, url) {
  title <- readLines(path, n = 5L, warn = FALSE)
  date <- sub('^"FILE CREATED: ([0-9]{4}-[0-9]{2}-[0-9]{2})".*$', "\\1", title[2L])
  if (length(title) != 5L || !isTRUE(grepl("CLINGEN GENE DISEASE VALIDITY CURATIONS", title[1L])) ||
      !isTRUE(grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", date))) {
    stop("ClinGen returned an unrecognized export.", call. = FALSE)
  }
  x <- utils::read.csv(path, skip = 4L, colClasses = "character", check.names = FALSE,
                       na.strings = "", fileEncoding = "UTF-8-BOM")
  columns <- c("GENE SYMBOL", "GENE ID (HGNC)", "DISEASE LABEL", "DISEASE ID (MONDO)",
               "MOI", "SOP", "CLASSIFICATION", "ONLINE REPORT", "CLASSIFICATION DATE", "GCEP")
  if (!all(columns %in% names(x))) stop("ClinGen export columns changed.", call. = FALSE)
  x <- x[!grepl("^\\++$", x[["GENE SYMBOL"]]), columns, drop = FALSE]
  if (!nrow(x)) stop("ClinGen returned no curations.", call. = FALSE)
  data <- data.frame(
    ensembl = NA_character_, hgnc_id = x[["GENE ID (HGNC)"]],
    disease = x[["DISEASE LABEL"]], disease_id = sub("^MONDO:", "MONDO_", x[["DISEASE ID (MONDO)"]]),
    original_disease_id = x[["DISEASE ID (MONDO)"]], study = x[["GCEP"]],
    evidence_type = "clinical_validity", classification = x[["CLASSIFICATION"]],
    inheritance = x[["MOI"]], curation_date = substr(x[["CLASSIFICATION DATE"]], 1L, 10L),
    method = x[["SOP"]], evidence_url = x[["ONLINE REPORT"]],
    record_id = sub("^.*/", "", x[["ONLINE REPORT"]]),
    variant_set = NA_character_, cases = NA_real_, effect = NA_real_, effect_type = NA_character_,
    p = NA_character_, p_mantissa = NA_real_, p_exponent = NA_integer_,
    cohort = NA_character_, ancestry = NA_character_, sample_size = NA_real_,
    carrier_cases = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_, pmid = NA_character_,
    stringsAsFactors = FALSE
  )
  attr(data, "provenance") <- list(source = "ClinGen Gene-Disease Validity",
    release = date, url = url, sha256 = digest::digest(file = path, algo = "sha256"))
  data
}

disClinGenTargets <- function(ids) {
  matches <- data.frame(ensembl = character(), hgnc_id = character())
  if (!length(ids)) return(matches)
  info <- suppressMessages(genInfo(ids, fields = "all", keepNA = FALSE))
  if (!"hgnc_id" %in% names(info)) return(matches)
  info <- unique(info[c("ensembl", "hgnc_id")])
  info <- info[info$ensembl %in% ids & grepl("^HGNC:[0-9]+$", info$hgnc_id), , drop = FALSE]
  ambiguous <- function(x) duplicated(x) | duplicated(x, fromLast = TRUE)
  info[!ambiguous(info$ensembl) & !ambiguous(info$hgnc_id), , drop = FALSE]
}


disPrimaryLoci <- function(ids) {
  columns <- c("input_id", "symbol", "ensembl")
  info <- suppressMessages(genInfo(ids, fields = "all", keepNA = FALSE))
  if (!all(c(columns, "hgnc_id", "chr") %in% names(info))) {
    return(data.frame(input_id = character(), symbol = character(), ensembl = character()))
  }
  by_input <- split(info, info$input_id)
  resolved <- lapply(by_input, function(rows) {
    chromosome <- sub("^chr", "", rows$chr, ignore.case = TRUE)
    primary <- chromosome %in% c(as.character(1:22), "X", "Y", "MT", "M")
    candidates <- unique(rows[primary, columns, drop = FALSE])
    if (any(!primary) && all(grepl("^HGNC:[0-9]+$", rows$hgnc_id)) &&
        length(unique(rows$hgnc_id)) == 1L && nrow(candidates) == 1L) return(candidates)
    rows[FALSE, columns]
  })
  dplyr::bind_rows(info[FALSE, columns], dplyr::bind_rows(resolved))
}
