#' Find tissue-specific expression associations for a gene
#'
#' Query human cis-eQTLs from GTEx v8 or mouse linkage peaks from BXD liver.
#'
#' @param gene One gene symbol. Human queries also accept an Ensembl gene ID,
#'   and mouse queries accept an Ensembl transcript ID.
#' @param tissue One or more GTEx tissue names or IDs, such as \code{"Liver"}
#'   or \code{"Whole_Blood"}. Omit to list the tissues. GTEx queries also
#'   accept unique partial names and \code{"blood"} for Whole Blood.
#'   Ambiguous names and close spellings give suggestions. For mouse use
#'   \code{"Liver"}.
#' @param rsid Optional human dbSNP rsID to check in the selected tissues.
#'   Required for \code{output = "genotype"}, which uses one variant.
#' @param n Number of variants per tissue, ranked by nominal P value.
#'   Use \code{Inf} for all records. With \code{rsid}, all matching alleles
#'   are shown. For \code{output = "compare"}, this is the total number of
#'   variants, ranked by tissue coverage and then smallest nominal P value.
#'   Mouse rows are transcript traits ordered by reported LRS.
#' @param output Use \code{"simple"} for the association table or
#'   \code{"full"} for additional source identifiers and coordinates.
#'   Human \code{"compare"} aligns the same GRCh38 variant and alleles
#'   across all requested tissues. Human \code{"genotype"} retrieves
#'   GTEx normalized expression values grouped by genotype for plotting.
#' @param org Use \code{"human"} for GTEx v8 or \code{"mouse"} for GeneNetwork
#'   BXD liver RNA-seq under chow diet.
#' @return A data frame. Without \code{tissue}, the table lists names and
#'   IDs for the tissues with published eQTL results. In an association
#'   table, \code{nes} is the normalized effect size for the
#'   alternative allele relative to the reference allele. \code{p} is the
#'   source nominal P value. \code{median_tpm} is that tissue's median
#'   expression across GTEx samples. \code{status} indicates whether GTEx
#'   reported a significant association. The \code{provenance} attribute
#'   records the dataset, assembly and source endpoints.
#'   For \code{"genotype"}, each row is one published expression observation.
#'   The \code{association} attribute contains the GTEx effect and nominal
#'   P value for each tissue. Expression is on the GTEx normalized scale.
#'   For mouse, the table reports the peak marker, its likelihood ratio
#'   statistic (\code{lrs}), the source additive effect and the mean expression
#'   in log2 RPKM. \code{peak_location} describes chromosome agreement and
#'   \code{distance_mb} gives the absolute difference from the reported
#'   gene position for same-chromosome peaks. The first mouse query downloads
#'   and caches the required trait data.
#' @details A tissue with no matching significant record has missing effect
#'   and P values. An API error stops the query. The reported tissue median
#'   summarizes expression across genotypes. The effect estimates are fitted
#'   separately for each tissue.
#'   The GTEx association table covers significant cis-eQTLs. Genotype
#'   queries use the dynamic GTEx endpoint for the requested variant.
#'   Mouse labels describe the
#'   location of reported peaks. Use a study-specific significance threshold
#'   and distance rule to classify mouse eQTLs as cis or trans.
#' @seealso \code{\link{plotQtl}()}, \code{\link{genExpr}()}, \code{\link{annotateSnp}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#genqtl}{Online function guide}
#' @examples
#' \donttest{
#' genQtl()
#' genQtl("FADS1", c("liver", "blood"), rsid = "rs174546")
#' genQtl("FADS1", c("Liver", "Whole Blood"), n = 3)
#' genQtl("FADS1", c("Liver", "Whole Blood"), rsid = "rs174546")
#' genQtl("FADS1", c("Liver", "Whole Blood"), output = "compare")
#' genQtl("FADS1", "Liver", rsid = "rs174546", output = "genotype")
#' genQtl("Fads1", "Liver", org = "mouse", output = "full")
#' }
#' @export
genQtl <- function(gene, tissue = NULL, rsid = NULL, n = 10,
                   output = c("simple", "full", "compare", "genotype"),
                   org = c("human", "mouse")) {
  org <- match.arg(org)
  if (is.null(tissue)) {
    if (org == "mouse") {
      message("GeneNetwork BXD eQTL tissue. Use tissue = 'Liver'.")
      return(data.frame(tissue = "Liver", tissue_id = "Liver"))
    }
    tissues <- qtlGtexRows("dataset/tissueSiteDetail")
    if ("hasEGenes" %in% names(tissues)) tissues <- tissues[tissues$hasEGenes %in% TRUE, ]
    message("GTEx v8 tissues with published cis-eQTLs. Use a name or ID in 'tissue'.")
    return(data.frame(tissue = tissues$tissueSiteDetail, tissue_id = tissues$tissueSiteDetailId))
  }
  if (missing(gene) || !is.character(gene) || length(gene) != 1L || !is.null(dim(gene)) ||
      anyNA(gene) || !nzchar(trimws(gene))) {
    stop("Supply one gene symbol or a supported Ensembl ID.", call. = FALSE)
  }
  if (!is.character(tissue) || !length(tissue) || !is.null(dim(tissue)) ||
      anyNA(tissue) || any(!nzchar(trimws(tissue)))) {
    stop("Supply one or more tissue names, such as 'Liver'.", call. = FALSE)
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
  if (org == "mouse") {
    if (!is.null(rsid)) stop("The 'rsid' filter is available for human GTEx queries.", call. = FALSE)
    if (!output %in% c("simple", "full")) stop("Use 'simple' or 'full' for BXD liver queries.", call. = FALSE)
    return(qtlBxd(trimws(gene), tissue, n, output))
  }
  if (output == "genotype" && is.null(rsid)) {
    stop("Supply an rsID for genotype-level expression.", call. = FALSE)
  }
  annotation <- contextGtexGene(trimws(gene))
  if (is.null(annotation)) stop("The gene was not found in GTEx v8.", call. = FALSE)

  tissues <- qtlGtexRows("dataset/tissueSiteDetail")
  tissues <- qtlMatchTissues(tissue, tissues)
  tissue_ids <- tissues$tissueSiteDetailId
  requested <- NULL
  if (!is.null(rsid)) {
    variants <- qtlGtexRows("dataset/variant", c(snpId = rsid))
    if (!nrow(variants)) stop("The rsID was not found in GTEx v8.", call. = FALSE)
    if (any(variants$snpId != rsid) || anyNA(variants$variantId) || anyDuplicated(variants$variantId)) {
      stop("GTEx returned unexpected variant mappings.", call. = FALSE)
    }
    requested <- variants$variantId
    if (output == "genotype") return(qtlGtexGenotypes(annotation, tissues, rsid, requested))
  }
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

  if (length(requested)) {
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

  if (output == "compare" && is.null(requested) && nrow(hits)) {
    joined <- split(seq_len(nrow(hits)), hits$variantId)
    coverage <- lengths(joined)
    min_p <- vapply(joined, function(i) min(hits$pValue[i]), numeric(1L))
    ranked <- order(-coverage, min_p, names(joined))
    requested <- names(joined)[utils::head(ranked, min(n, length(ranked)))]
  }

  result <- dplyr::bind_rows(lapply(seq_along(tissue_ids), function(i) {
    selected <- which(hits$tissueSiteDetailId == tissue_ids[i])
    if (is.null(requested)) {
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
    identifiers <- as.character(hits$snpId %||% NA_character_)[ranked]
    if (output == "compare" && is.null(rsid) && length(requested)) {
      identifiers <- as.character(hits$snpId %||% NA_character_)[match(variant, hits$variantId)]
    }
    data.frame(gene = annotation$geneSymbol, tissue = tissues$tissueSiteDetail[i],
               rsid = if (!is.null(rsid)) rsid else identifiers,
               effect_allele = vapply(alleles, "[", character(1L), 4L),
               nes = as.numeric(hits$nes %||% NA_real_)[ranked],
               p = as.numeric(hits$pValue %||% NA_real_)[ranked], median_tpm = median_tpm[i],
               status = ifelse(is.na(ranked), "no_significant_record", "significant_record"),
               ref = vapply(alleles, "[", character(1L), 3L),
               variant = variant, gene_id = annotation$gencodeId)
  }))
  if (output == "compare") {
    result <- result[order(match(result$variant, requested),
                           match(result$tissue, tissues$tissueSiteDetail)), , drop = FALSE]
    rownames(result) <- NULL
  }
  if (output == "simple") result[c("ref", "variant", "gene_id")] <- NULL
  attr(result, "provenance") <- list(dataset = "gtex_v8", assembly = "GRCh38",
                                    associations = "https://gtexportal.org/api/v2/association/singleTissueEqtl",
                                    expression = "https://gtexportal.org/api/v2/expression/medianGeneExpression")
  result
}

qtlMatchTissues <- function(tissue, choices) {
  key <- function(x) gsub("[^[:alnum:]]", "", tolower(x))
  ids <- key(choices$tissueSiteDetailId)
  labels <- choices$tissueSiteDetail
  label_keys <- key(labels)
  short_keys <- key(sub("^[^-]+ - ", "", labels))
  short_keys[ids == "wholeblood"] <- "blood"
  queries <- key(tissue)
  index <- match(queries, ids)
  unmatched <- which(is.na(index))
  index[unmatched] <- match(queries[unmatched], label_keys)
  matched <- index
  for (i in which(is.na(index))) {
    query <- queries[i]
    candidates <- if (query == "blood") {
      which(ids == "wholeblood")
    } else if (nchar(query) >= 3L) {
      which(grepl(query, ids, fixed = TRUE) | grepl(query, label_keys, fixed = TRUE))
    } else integer()
    if (length(candidates) > 1L) {
      stop("GTEx v8 tissue '", tissue[i], "' matches multiple tissues. Enter one of these names.\n  ",
           paste(labels[candidates], collapse = "\n  "), call. = FALSE)
    }
    if (length(candidates) == 1L) {
      index[i] <- candidates
      next
    }
    distance <- pmin(utils::adist(query, ids), utils::adist(query, label_keys), utils::adist(query, short_keys))
    close <- which(nchar(query) >= 3L & distance <= min(2L, nchar(query) %/% 2L))
    suggestions <- utils::head(close[order(distance[close], labels[close])], 5L)
    hint <- if (length(suggestions)) paste0(" Did you mean ", paste(labels[suggestions], collapse = ", "), "?")
    stop("Unknown GTEx v8 tissue '", tissue[i], "'.", hint,
         " Run genQtl() to see the tissue list.", call. = FALSE)
  }
  resolved <- is.na(matched) & !duplicated(index)
  if (any(resolved)) {
    message("GTEx v8 tissue matched ",
            paste(sQuote(tissue[resolved]), "to", sQuote(labels[index[resolved]]), collapse = ", "), ".")
  }
  choices[unique(index), , drop = FALSE]
}

qtlGtexGenotypes <- function(gene, tissues, rsid, variant) {
  if (length(variant) != 1L) {
    stop("This rsID maps to multiple GTEx variants. Use 'full' to inspect the alleles.", call. = FALSE)
  }
  alleles <- strsplit(variant, "_", fixed = TRUE)[[1L]]
  if (length(alleles) != 5L || alleles[5L] != "b38") {
    stop("GTEx returned an unexpected GRCh38 variant ID.", call. = FALSE)
  }
  ref <- alleles[3L]
  alt <- alleles[4L]
  genotypes <- paste(c(ref, ref, alt), c(ref, alt, alt), sep = "/")
  url <- "https://gtexportal.org/api/v2/association/dyneqtl"
  records <- lapply(seq_len(nrow(tissues)), function(i) {
    tissue <- tissues$tissueSiteDetail[i]
    tissue_id <- tissues$tissueSiteDetailId[i]
    response <- tryCatch(contextJson(url, c(datasetId = "gtex_v8", gencodeId = gene$gencodeId,
      variantId = variant, tissueSiteDetailId = tissue_id)), error = function(e) {
      stop("GTEx genotype query failed for ", tissue, ". ", conditionMessage(e), call. = FALSE)
    })
    dosage <- response$genotypes
    expression <- response$data
    counts <- c(response$homoRefCount, response$hetCount, response$homoAltCount)
    if (!identical(response$gencodeId, gene$gencodeId) || !identical(response$variantId, variant) ||
        !identical(response$tissueSiteDetailId, tissue_id) || !is.numeric(expression) ||
        !length(expression) || any(!is.finite(expression)) || !is.numeric(dosage) ||
        length(dosage) != length(expression) ||
        !all(dosage %in% 0:2) || !identical(as.numeric(table(factor(dosage, levels = 0:2))), as.numeric(counts))) {
      stop("GTEx returned unexpected genotype-expression records for ", tissue, ".", call. = FALSE)
    }
    list(data = data.frame(gene = gene$geneSymbol, tissue = tissue, rsid = rsid,
                           genotype = genotypes[dosage + 1L], dosage = dosage, expression = expression),
         association = data.frame(tissue = tissue, nes = response$nes, p = response$pValue))
  })
  result <- dplyr::bind_rows(lapply(records, "[[", "data"))
  attr(result, "association") <- dplyr::bind_rows(lapply(records, "[[", "association"))
  attr(result, "provenance") <- list(dataset = "gtex_v8", assembly = "GRCh38", source = url,
                                    gene_id = gene$gencodeId, variant = variant)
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
