#' Import an fgsea result
#'
#' Use reported enrichment statistics in Genekitr. Supply the original ranked
#' vector and complete gene sets to redraw a running score.
#' @param x A data frame returned by fgsea with a list column \code{leadingEdge}.
#' @param ranks Original named ranking. Supply together with \code{geneset}.
#' @param geneset Original named list of member vectors, two-column membership
#'   table, or collection from geneset.
#' @param exponent Original fgsea \code{gseaParam} for curve reconstruction.
#' @return A list for \code{plotGSEA()}. The pathway table keeps the original ES,
#'   NES, P value, adjusted P value and leading edge. The original fgsea table
#'   is in \code{source_result}. With ranks and sets, \code{pathwayGenes()} can
#'   inspect membership and ranking scores.
#' @seealso \code{plotGSEA()}, \code{importCP()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/import-and-plot.html#importfgsea}{Online function guide}
#' @export
importFGSEA <- function(x, ranks = NULL, geneset = NULL, exponent = 1) {
  fields <- c("pathway", "ES", "NES", "pval", "padj", "size", "leadingEdge")
  if (!is.data.frame(x) || !all(fields %in% names(x)) || !is.list(x$leadingEdge) ||
      !all(vapply(x$leadingEdge, function(ids) is.atomic(ids) && !anyNA(ids), logical(1L)))) {
    stop("Supply an fgsea data frame with its leadingEdge list column.", call. = FALSE)
  }
  ids <- as.character(x$pathway)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids) ||
      !all(vapply(x[c("ES", "NES", "pval", "padj", "size")],
                  function(v) is.numeric(v) && !is.complex(v), logical(1L)))) {
    stop("Use unique pathway IDs and numeric fgsea statistics.", call. = FALSE)
  }
  if (xor(is.null(ranks), is.null(geneset))) {
    stop("Supply both the original ranks and gene sets to redraw the curves.", call. = FALSE)
  }
  if (!is.numeric(exponent) || is.complex(exponent) || length(exponent) != 1L ||
      !is.finite(exponent) || exponent < 0) {
    stop("'exponent' must be the nonnegative fgsea gseaParam value.", call. = FALSE)
  }
  rank_table <- sets <- term_names <- NULL
  if (!is.null(ranks)) {
    if (!is.numeric(ranks) || is.complex(ranks) || !is.null(dim(ranks)) ||
        !length(ranks) || any(!is.finite(ranks)) || is.null(names(ranks)) ||
        anyNA(names(ranks)) || any(!nzchar(names(ranks))) || anyDuplicated(names(ranks))) {
      stop("Supply finite original ranking scores with unique gene IDs.", call. = FALSE)
    }
    ranks <- sort(ranks, decreasing = TRUE, method = "radix")
    rank_table <- data.frame(ID = names(ranks), logfc = unname(ranks))
    sets <- geneset
    if (is.list(geneset) && is.data.frame(geneset$geneset)) {
      sets <- geneset$geneset
      term_names <- geneset$geneset_name
    } else if (is.list(geneset) && !is.data.frame(geneset) &&
               !is.null(names(geneset)) && !anyDuplicated(names(geneset))) {
      sets <- data.frame(term = rep(names(geneset), lengths(geneset)),
                         gene = as.character(unlist(geneset, use.names = FALSE)))
    }
    if (!is.data.frame(sets) || ncol(sets) < 2L) {
      stop("Supply the complete pathway membership used to run fgsea.", call. = FALSE)
    }
    members <- split(as.character(sets[[2L]]), sets[[1L]])
    tested <- lapply(members[ids], intersect, y = names(ranks))
    edge_in_set <- Map(function(edge, genes) all(as.character(edge) %in% genes),
                       x$leadingEdge, tested)
    if (any(!ids %in% names(members)) || anyNA(x$size) ||
        any(lengths(tested) != x$size) || !all(unlist(edge_in_set))) {
      stop("The supplied ranks and gene sets differ from the fgsea result.", call. = FALSE)
    }
  }
  edge <- lapply(x$leadingEdge, as.character)
  tab <- data.frame(ID = ids, Description = enrichmentDescriptions(ids, term_names),
                    setSize = x$size, enrichmentScore = x$ES, NES = x$NES,
                    pvalue = x$pval, p.adjust = x$padj,
                    core_enriched_geneID = vapply(edge, paste, collapse = "/", FUN.VALUE = ""),
                    core_enriched_count = lengths(edge))
  result <- list(gsea_df = tab, genelist = rank_table, geneset = sets,
                 exponent = data.frame(exponent = exponent), org = data.frame(org = NA_character_),
                 source_result = x)
  attr(result, "gsea_statistics") <- data.frame(pathway = ids, ES = x$ES, NES = x$NES,
                                                 pval = x$pval, padj = x$padj)
  attr(result, "annotation") <- attr(geneset, "annotation", exact = TRUE)
  attr(result, "enrichment_provenance") <- list(method = "GSEA", source = "fgsea",
    exponent = exponent, annotation = attr(geneset, "annotation", exact = TRUE),
    geneset_sha256 = if (!is.null(sets)) digest::digest(sets, algo = "sha256"),
    input_sha256 = if (!is.null(ranks)) digest::digest(ranks, algo = "sha256"))
  result
}
