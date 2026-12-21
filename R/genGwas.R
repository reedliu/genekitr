#' Find published human GWAS associations by variant
#'
#' Look up traits and study accessions in the NHGRI-EBI GWAS Catalog.
#' @param rsid One or more human dbSNP rsIDs.
#' @param n Maximum number of records per variant, ordered by P value.
#'   Use \code{Inf} for all returned records.
#' @param output Use \code{"simple"} for traits, reported alleles, P values
#'   and studies. \code{"full"} adds the reported effect, PMID and study URL.
#' @return A data frame. \code{p} is text in scientific notation to retain
#'   very small values. \code{status} distinguishes reported associations
#'   from variants with no Catalog record. The \code{provenance} attribute
#'   records the source API and retrieval date.
#' @details Studies can report multiple traits or analyses for one variant.
#'   The allele and effect are reported on the study's scale. Use the study
#'   identifiers to check the population, model and effect definition. A shared
#'   rsID in GWAS and eQTL results can guide follow-up of the locus. Assess
#'   a shared genetic signal with regional summary statistics and LD.
#' @seealso \code{\link{plotGwas}()}, \code{\link{genQtl}()}, \code{\link{annotateSnp}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#gengwas}{Online function guide}
#' @examples
#' \donttest{
#' genGwas("rs174546", n = 5)
#' }
#' @export
genGwas <- function(rsid, n = 20, output = c("simple", "full")) {
  if (!is.character(rsid) || !length(rsid) || !is.null(dim(rsid)) || anyNA(rsid) ||
      !all(isSnpId(tolower(trimws(rsid))))) {
    stop("Supply one or more dbSNP rsIDs such as 'rs174546'.", call. = FALSE)
  }
  if (!is.numeric(n) || is.complex(n) || length(n) != 1L || !is.null(dim(n)) || is.na(n) ||
      n < 1 || n != floor(n)) {
    stop("'n' must be a positive whole number or Inf.", call. = FALSE)
  }
  output <- match.arg(output)
  ids <- unique(tolower(trimws(rsid)))
  api <- "https://www.ebi.ac.uk/gwas/api/v2/variants/"
  result <- dplyr::bind_rows(lapply(ids, function(id) {
    records <- gwasVariantRecords(paste0(api, id, "/associations"))
    if (!length(records)) {
      return(data.frame(rsid = id, trait = NA_character_, allele = NA_character_, p = NA_character_,
                        study = NA_character_, status = "no_catalog_record", effect = NA_character_,
                        pmid = NA_character_, study_url = NA_character_))
    }
    p_values <- vapply(records, function(record) {
      mantissa <- record$pValue
      exponent <- record$pValueExponent
      if (length(mantissa) != 1L || length(exponent) != 1L || !is.numeric(mantissa) ||
          !is.numeric(exponent) || !is.finite(mantissa) || mantissa <= 0 ||
          !is.finite(exponent) || exponent != trunc(exponent) || log10(mantissa) + exponent > 0) {
        stop("GWAS Catalog returned an invalid P value for ", id, ".", call. = FALSE)
      }
      log10(mantissa) + exponent
    }, numeric(1L))
    ranked <- utils::head(order(p_values), min(n, length(records)))
    dplyr::bind_rows(lapply(records[ranked], function(record) {
      alleles <- vapply(record$riskAllele, function(allele) allele$label %||% NA_character_, character(1L))
      if (length(alleles) == 1L && isTRUE(startsWith(alleles, paste0(id, "-")))) {
        alleles <- substring(alleles, nchar(id) + 2L)
      }
      study <- record$accessionId %||% NA_character_
      odds_ratio <- if (!is.null(record$orValue)) paste("OR =", record$orValue)
      data.frame(rsid = id, trait = gwasLabel(record$traitName),
                 allele = gwasLabel(alleles, record$riskAlleleSep %||% ", "),
                 p = paste0(record$pValue, "e", record$pValueExponent), study = study,
                 status = "reported", effect = gwasLabel(c(record$beta, odds_ratio)),
                 pmid = record$pubmedId %||% NA_character_,
                 study_url = if (is.na(study)) NA_character_ else paste0("https://www.ebi.ac.uk/gwas/studies/", study))
    }))
  }))
  if (output == "simple") result[c("effect", "pmid", "study_url")] <- NULL
  attr(result, "provenance") <- list(source = "NHGRI-EBI GWAS Catalog", api = api,
                                    retrieved = format(Sys.time(), "%Y-%m-%d", tz = "UTC"))
  result
}

gwasLabel <- function(values, sep = ", ") {
  values <- as.character(unlist(values, use.names = FALSE))
  values <- values[!is.na(values) & nzchar(values)]
  if (length(values)) paste(values, collapse = sep) else NA_character_
}

gwasVariantRecords <- function(url) {
  fetch <- function(page) {
    query <- c(size = "500", page = as.character(page))
    handle <- curl::new_handle(connecttimeout = 5, timeout = 25)
    response <- curl::curl_fetch_memory(contextQueryURL(url, query), handle)
    if (response$status_code != 200L) {
      stop("GWAS Catalog returned HTTP ", response$status_code, ".", call. = FALSE)
    }
    jsonlite::fromJSON(rawToChar(response$content), simplifyVector = FALSE)
  }
  first <- fetch(0L)
  pages <- first$page$totalPages
  total <- first$page$totalElements
  fields <- c(pages, total)
  if (length(fields) != 2L || !is.numeric(fields) ||
      any(!is.finite(fields) | fields < 0 | fields != floor(fields))) {
    stop("GWAS Catalog returned invalid pagination.", call. = FALSE)
  }
  records <- first$`_embedded`$associations
  if (!isTRUE(first$page$number == 0L)) stop("GWAS Catalog returned an unexpected page.", call. = FALSE)
  if (pages > 1L) {
    for (page in seq_len(pages - 1L)) {
      response <- fetch(page)
      if (!isTRUE(response$page$number == page) || !isTRUE(response$page$totalElements == total) ||
          !isTRUE(response$page$totalPages == pages)) {
        stop("GWAS Catalog results changed during the query. Try again.", call. = FALSE)
      }
      records <- c(records, response$`_embedded`$associations)
    }
  }
  if (length(records) != total) stop("GWAS Catalog returned incomplete results.", call. = FALSE)
  records
}
