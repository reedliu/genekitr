#' Compare single-cell conditions by biological replicate
#'
#' Fit edgeR quasi-likelihood models to \code{cellBulk()} counts by cell type.
#' @param x Result from \code{cellBulk()} with condition metadata.
#' @param contrast Two conditions in the order reference, comparison.
#' @param paired Set \code{TRUE} for paired conditions within donors.
#' @param min_reps Minimum eligible donors per condition or complete donor
#'   pairs. The default is two.
#'
#' @return A data frame of all tested genes with \code{gene_id}, \code{group}
#'   (cell type), \code{log2fc}, \code{p_value}, \code{p_adjust} and \code{stat}.
#'   \code{stat} is the signed square root of the quasi-likelihood F statistic.
#'   The \code{coverage} attribute records donor counts, tested genes and skipped
#'   cell types. The \code{samples} attribute identifies the included and excluded
#'   sample-level libraries.
#' @details Counts from the same donor and condition in a cell type are summed
#'   before modeling. Paired models include a donor term and use donors observed
#'   in both conditions. Unpaired models require distinct donors across
#'   conditions. edgeR filters low-expression genes, uses TMM normalization
#'   and adjusts P values by Benjamini--Hochberg within each cell type.
#'   Supply the returned table to \code{cellEnrich(scope = "all_tested")}.
#' @seealso \code{\link{cellBulk}()}, \code{\link{cellEnrich}()} \cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#cellde}{Online function guide}
#' @export
cellDE <- function(x, contrast, paired = FALSE, min_reps = 2L) {
  if (!inherits(x, "genekitr_cell_bulk") ||
      !identical(x$samples$bulk_id, colnames(x$counts))) {
    stop("Supply the result from cellBulk().", call. = FALSE)
  }
  if (!is.character(contrast) || length(contrast) != 2L || anyNA(contrast) ||
      anyDuplicated(contrast) || !all(contrast %in% x$samples$condition)) {
    stop("Supply two conditions from cellBulk(), in reference and comparison order.",
         call. = FALSE)
  }
  if (!is.logical(paired) || length(paired) != 1L || is.na(paired)) {
    stop("'paired' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(min_reps) || length(min_reps) != 1L || !is.finite(min_reps) ||
      min_reps < 2 || min_reps != floor(min_reps)) {
    stop("'min_reps' must be an integer of at least two.", call. = FALSE)
  }
  if (!requireNamespace("edgeR", quietly = TRUE)) {
    stop("Install edgeR with BiocManager::install('edgeR') to run cellDE().", call. = FALSE)
  }
  by_cell <- split(seq_len(nrow(x$samples)), x$samples$cell_type)
  results <- lapply(by_cell, function(i) {
    cellDEGroup(x$counts, x$samples[i, ], contrast, paired, min_reps)
  })
  blank <- data.frame(gene_id = character(), group = character(), log2fc = numeric(),
                      p_value = numeric(), p_adjust = numeric(), stat = numeric())
  output <- dplyr::bind_rows(c(list(blank), lapply(results, "[[", "de")))
  attr(output, "coverage") <- dplyr::bind_rows(lapply(results, "[[", "coverage"))
  attr(output, "samples") <- dplyr::bind_rows(lapply(results, "[[", "samples"))
  attr(output, "contrast") <- contrast
  skipped <- sum(attr(output, "coverage")$status != "tested")
  if (skipped) message(skipped, " cell type(s) skipped. See the 'coverage' attribute.")
  output
}

cellDEGroup <- function(counts, samples, contrast, paired, min_reps) {
  use <- samples$included & samples$condition %in% contrast
  ref <- unique(samples$donor[use & samples$condition %in% contrast[1L]])
  target <- unique(samples$donor[use & samples$condition %in% contrast[2L]])
  pairs <- intersect(ref, target)
  status <- "tested"
  if (paired) {
    use <- use & samples$donor %in% pairs
    if (length(pairs) < min_reps) status <- "too_few_pairs"
  } else if (length(pairs)) {
    status <- "overlapping_donors"
  } else if (min(length(ref), length(target)) < min_reps) {
    status <- "too_few_donors"
  }

  group <- samples$cell_type[1L]
  de <- NULL
  if (status == "tested") {
    selected <- samples[use, ]
    keys <- dplyr::group_by(selected, .data$donor, .data$condition)
    index <- dplyr::group_indices(keys)
    membership <- Matrix::sparseMatrix(i = seq_along(index), j = index, x = 1)
    y <- as.matrix(counts[, selected$bulk_id, drop = FALSE] %*% membership)
    bio <- selected[match(seq_len(max(index)), index), ]
    bio$condition <- factor(bio$condition, contrast)
    bio$donor <- factor(bio$donor)
    design <- stats::model.matrix(if (paired) ~ donor + condition else ~ condition, data = bio)
    dge <- edgeR::DGEList(counts = y)
    keep <- edgeR::filterByExpr(dge, group = bio$condition)
    if (!any(keep)) {
      status <- "no_expressed_genes"
    } else {
      normalize <- if ("normLibSizes" %in% getNamespaceExports("edgeR")) {
        edgeR::normLibSizes
      } else {
        edgeR::calcNormFactors
      }
      dge <- normalize(dge[keep, , keep.lib.sizes = FALSE])
      dge <- edgeR::estimateDisp(dge, design)
      fit <- edgeR::glmQLFit(dge, design)
      table <- edgeR::glmQLFTest(fit, coef = ncol(design))$table
      de <- data.frame(gene_id = rownames(table), group = group, log2fc = table$logFC,
        p_value = table$PValue, p_adjust = stats::p.adjust(table$PValue, method = "BH"),
        stat = sign(table$logFC) * sqrt(table$F), row.names = NULL)
    }
  }
  samples$used <- use & status == "tested"
  coverage <- data.frame(group = group, reference = contrast[1L], comparison = contrast[2L],
    reference_donors = length(ref), comparison_donors = length(target),
    paired_donors = if (paired) length(pairs) else NA_integer_,
    genes_tested = NROW(de), status = status)
  list(de = de, coverage = coverage, samples = samples)
}
