#' Find tissue-specific expression associations for a human gene
#'
#' Query significant cis-eQTLs and tissue median expression from GTEx v8.
#'
#' @param gene One human gene symbol or Ensembl gene ID.
#' @param tissue One or more GTEx tissue names or IDs, such as \code{"Liver"}
#'   or \code{"Whole_Blood"}.
#' @param rsid Optional dbSNP rsID to check in the selected tissues.
#' @param n Number of variants per tissue, ranked by nominal P value.
#'   Use \code{Inf} for all records. With \code{rsid}, all matching alleles
#'   are shown.
#' @param output Use \code{"simple"} for the association table or
#'   \code{"full"} to include the reference allele and versioned IDs.
#' @return A data frame. \code{nes} is the normalized effect size for the
#'   alternative allele relative to the reference allele. \code{p} is the
#'   source nominal P value. \code{median_tpm} is that tissue's median
#'   expression across GTEx samples. \code{status} indicates whether GTEx
#'   reported a significant association. The \code{provenance} attribute
#'   records the dataset, assembly and source endpoints.
#' @details A tissue with no matching significant record has missing effect
#'   and P values. An API error stops the query. The reported tissue median
#'   summarizes expression across genotypes. The effect estimates are fitted
#'   separately for each tissue.
#' @seealso \code{\link{genExpr}()}, \code{\link{annotateSnp}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#genqtl}{Online function guide}
#' @examples
#' \donttest{
#' genQtl("FADS1", c("Liver", "Whole Blood"), n = 3)
#' genQtl("FADS1", c("Liver", "Whole Blood"), rsid = "rs174546")
#' }
#' @export
genQtl <- function(gene, tissue, rsid = NULL, n = 10, output = c("simple", "full")) {
  if (!is.character(gene) || length(gene) != 1L || !is.null(dim(gene)) || anyNA(gene) || !nzchar(trimws(gene))) {
    stop("Supply one human gene symbol or Ensembl gene ID.", call. = FALSE)
  }
  if (missing(tissue) || !is.character(tissue) || !length(tissue) || !is.null(dim(tissue)) ||
      anyNA(tissue) || any(!nzchar(trimws(tissue)))) {
    stop("Supply one or more GTEx tissue names, such as 'Liver'.", call. = FALSE)
  }
  if (!is.null(rsid) && (!is.character(rsid) || length(rsid) != 1L || !is.null(dim(rsid)) ||
                       anyNA(rsid) || !isSnpId(rsid))) {
    stop("Supply one dbSNP rsID.", call. = FALSE)
  }
  if (!is.numeric(n) || is.complex(n) || length(n) != 1L || !is.null(dim(n)) || anyNA(n) ||
      n < 1 || n != floor(n)) {
    stop("'n' must be a positive whole number or Inf.", call. = FALSE)
  }
  output <- match.arg(output)
  annotation <- contextGtexGene(trimws(gene))
  if (is.null(annotation)) stop("The gene was not found in GTEx v8.", call. = FALSE)

  tissues <- qtlGtexRows("dataset/tissueSiteDetail")
  tissue_key <- function(x) gsub("[^[:alnum:]]", "", tolower(x))
  index <- match(tissue_key(tissue), tissue_key(tissues$tissueSiteDetailId))
  missing_labels <- is.na(index)
  index[missing_labels] <- match(tissue_key(tissue[missing_labels]), tissue_key(tissues$tissueSiteDetail))
  if (anyNA(index)) {
    stop("Unknown GTEx v8 tissue: ", paste(tissue[is.na(index)], collapse = ", "), ".", call. = FALSE)
  }
  tissues <- tissues[unique(index), ]
  tissue_ids <- tissues$tissueSiteDetailId
  query <- c(gencodeId = annotation$gencodeId,
             stats::setNames(tissue_ids, rep("tissueSiteDetailId", length(tissue_ids))))
  expression <- qtlGtexRows("expression/medianGeneExpression", query)
  if (nrow(expression) && (any(expression$gencodeId != annotation$gencodeId) ||
                          any(!expression$tissueSiteDetailId %in% tissue_ids) ||
                          anyDuplicated(expression$tissueSiteDetailId) ||
                          !is.numeric(expression$median) || any(!is.finite(expression$median)) ||
                          !identical(unique(expression$unit), "TPM"))) {
    stop("GTEx returned unexpected expression records.", call. = FALSE)
  }
  median_tpm <- rep(NA_real_, length(tissue_ids))
  if (nrow(expression)) median_tpm <- expression$median[match(tissue_ids, expression$tissueSiteDetailId)]

  requested <- NULL
  if (!is.null(rsid)) {
    variants <- qtlGtexRows("dataset/variant", c(snpId = rsid))
    if (!nrow(variants)) stop("The rsID was not found in GTEx v8.", call. = FALSE)
    if (any(variants$snpId != rsid) || anyNA(variants$variantId) || anyDuplicated(variants$variantId)) {
      stop("GTEx returned unexpected variant mappings.", call. = FALSE)
    }
    requested <- variants$variantId
    query <- c(query, stats::setNames(requested, rep("variantId", length(requested))))
  }
  hits <- qtlGtexRows("association/singleTissueEqtl", query)
  if (nrow(hits) && (any(hits$gencodeId != annotation$gencodeId) ||
                    any(!hits$tissueSiteDetailId %in% tissue_ids) ||
                    anyNA(hits$variantId) || anyDuplicated(hits[c("tissueSiteDetailId", "variantId")]) ||
                    !is.numeric(hits$pValue) || any(!is.finite(hits$pValue) | hits$pValue < 0 | hits$pValue > 1) ||
                    !is.numeric(hits$nes) || any(!is.finite(hits$nes)) ||
                    (!is.null(rsid) && (any(!hits$variantId %in% requested) || any(hits$snpId != rsid))))) {
    stop("GTEx returned unexpected association records.", call. = FALSE)
  }

  result <- dplyr::bind_rows(lapply(seq_along(tissue_ids), function(i) {
    selected <- which(hits$tissueSiteDetailId == tissue_ids[i])
    if (is.null(rsid)) {
      ranked <- selected[order(hits$pValue[selected], hits$variantId[selected])]
      ranked <- ranked[seq_len(min(n, length(ranked)))]
      variant <- if (length(ranked)) hits$variantId[ranked] else NA_character_
    } else {
      variant <- requested
      ranked <- selected[match(variant, hits$variantId[selected])]
    }
    if (!length(ranked)) ranked <- rep(NA_integer_, length(variant))
    alleles <- strsplit(variant, "_", fixed = TRUE)
    if (any(!is.na(variant) & (lengths(alleles) != 5L | !endsWith(variant, "_b38")))) {
      stop("GTEx returned unexpected GRCh38 variant IDs.", call. = FALSE)
    }
    data.frame(gene = annotation$geneSymbol, tissue = tissues$tissueSiteDetail[i],
               rsid = if (!is.null(rsid)) rsid else as.character(hits$snpId %||% NA_character_)[ranked],
               effect_allele = vapply(alleles, "[", character(1L), 4L),
               nes = as.numeric(hits$nes %||% NA_real_)[ranked],
               p = as.numeric(hits$pValue %||% NA_real_)[ranked], median_tpm = median_tpm[i],
               status = ifelse(is.na(ranked), "no_significant_record", "significant_record"),
               ref = vapply(alleles, "[", character(1L), 3L),
               variant = variant, gene_id = annotation$gencodeId)
  }))
  if (output == "simple") result[c("ref", "variant", "gene_id")] <- NULL
  attr(result, "provenance") <- list(dataset = "gtex_v8", assembly = "GRCh38",
                                    associations = "https://gtexportal.org/api/v2/association/singleTissueEqtl",
                                    expression = "https://gtexportal.org/api/v2/expression/medianGeneExpression")
  result
}

qtlGtexRows <- function(endpoint, query = NULL) {
  fetch <- function(page) contextJson(paste0("https://gtexportal.org/api/v2/", endpoint),
                                      c(query, datasetId = "gtex_v8", itemsPerPage = 1000, page = page))
  first <- fetch(0)
  paging <- first$paging_info
  if (!is.numeric(paging$numberOfPages) || length(paging$numberOfPages) != 1L ||
      !is.finite(paging$numberOfPages) || paging$numberOfPages < 0L ||
      paging$numberOfPages != floor(paging$numberOfPages) ||
      length(paging$totalNumberOfItems) != 1L) {
    stop("GTEx returned invalid pagination.", call. = FALSE)
  }
  pages <- list(first)
  if (paging$numberOfPages > 1L) {
    pages <- c(pages, lapply(seq_len(paging$numberOfPages - 1L), fetch))
  }
  result <- dplyr::bind_rows(lapply(seq_along(pages), function(i) {
    response <- pages[[i]]
    if (!isTRUE(response$paging_info$page == i - 1L) ||
        !identical(response$paging_info$totalNumberOfItems, paging$totalNumberOfItems) ||
        (length(response$data) && !is.data.frame(response$data))) {
      stop("GTEx returned inconsistent pages.", call. = FALSE)
    }
    response$data
  }))
  if (!isTRUE(nrow(result) == paging$totalNumberOfItems)) stop("GTEx returned incomplete results.", call. = FALSE)
  result
}
