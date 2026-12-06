#' Compare single-cell conditions by biological replicate
#'
#' Fit edgeR quasi-likelihood models to \code{cellBulk()} counts by cell type.
#' @param x Result from \code{cellBulk()} with condition metadata.
#' @param contrast Two conditions in the order reference, comparison.
#' @param paired Set \code{TRUE} for paired conditions within donors.
#' @param min_reps Minimum eligible donors per condition or complete donor
#'   pairs. The default is two.
#' @param compare Set \code{TRUE} to also fit limma-voom and DESeq2 on the
#'   same donor libraries, design and prefiltered genes.
#'
#' @return A data frame of all tested genes with \code{gene_id}, \code{group}
#'   (cell type), \code{log2fc}, \code{p_value}, \code{p_adjust} and \code{stat}.
#'   \code{stat} is the signed square root of the quasi-likelihood F statistic.
#'   The \code{coverage} attribute records donor counts, tested genes and skipped
#'   cell types. The \code{samples} attribute identifies the included and excluded
#'   sample-level libraries.
#'   With \code{compare = TRUE}, rows are ordered by the edgeR P value within
#'   each cell type. Additional columns show median CPM, donors with nonzero
#'   counts and direction agreement. Use \code{attr(de, "methods")} for each
#'   method's effect, P value and adjusted P value, and
#'   \code{attr(de, "method_issues")} for model errors by cell type.
#' @details Counts from the same donor and condition in a cell type are summed
#'   before modeling. Paired models include a donor term and use donors observed
#'   in both conditions. Unpaired models require distinct donors across
#'   conditions. edgeR filters low-expression genes, uses TMM normalization
#'   and adjusts P values by Benjamini--Hochberg within each cell type.
#'   Median CPM uses the total raw counts in each donor library. limma-voom
#'   uses the edgeR TMM factors. DESeq2 uses median-ratio size factors and
#'   uses positive counts to estimate size factors when each retained gene
#'   contains a zero. Each method adjusts its own P values within each
#'   cell type. Direction agreement compares the fitted effect signs.
#'   Supply the returned table to \code{cellEnrich(scope = "all_tested")}.
#' @seealso \code{\link{cellBulk}()}, \code{\link{cellEnrich}()} \cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#cellde}{Online function guide}
#' @export
cellDE <- function(x, contrast, paired = FALSE, min_reps = 2L, compare = FALSE) {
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
  if (!is.logical(compare) || length(compare) != 1L || is.na(compare)) {
    stop("'compare' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(min_reps) || length(min_reps) != 1L || !is.finite(min_reps) ||
      min_reps < 2 || min_reps != floor(min_reps)) {
    stop("'min_reps' must be an integer of at least two.", call. = FALSE)
  }
  if (!requireNamespace("edgeR", quietly = TRUE)) {
    stop("Install edgeR with BiocManager::install('edgeR') to run cellDE().", call. = FALSE)
  }
  if (compare) {
    packages <- c("limma", "DESeq2")
    missing <- packages[!vapply(packages, requireNamespace, logical(1L), quietly = TRUE)]
    if (length(missing)) {
      stop("Install comparison methods with BiocManager::install(c(",
           paste(dQuote(missing, q = FALSE), collapse = ", "), ")).", call. = FALSE)
    }
  }
  by_cell <- split(seq_len(nrow(x$samples)), x$samples$cell_type)
  results <- lapply(by_cell, function(i) {
    cellDEGroup(x$counts, x$samples[i, ], contrast, paired, min_reps, compare)
  })
  blank <- data.frame(gene_id = character(), group = character(), log2fc = numeric(),
                      p_value = numeric(), p_adjust = numeric(), stat = numeric())
  output <- dplyr::bind_rows(c(list(blank), lapply(results, "[[", "de")))
  if (compare) {
    if (!nrow(output)) {
      output$reference_cpm <- numeric()
      output$comparison_cpm <- numeric()
      output$reference_detected <- integer()
      output$comparison_detected <- integer()
      output$agreement <- character()
    }
    output <- output[order(output$group, output$p_value, output$gene_id), , drop = FALSE]
    rownames(output) <- NULL
    method_cols <- blank[c("gene_id", "group", "log2fc", "p_value", "p_adjust")]
    method_cols$method <- character()
    attr(output, "methods") <- dplyr::bind_rows(c(list(method_cols), lapply(results, "[[", "methods")))
    issues <- data.frame(group = character(), method = character(), message = character())
    attr(output, "method_issues") <- dplyr::bind_rows(c(list(issues), lapply(results, "[[", "issues")))
    if (nrow(attr(output, "method_issues"))) {
      message("Some comparison fits failed. See the 'method_issues' attribute.")
    }
  }
  attr(output, "coverage") <- dplyr::bind_rows(lapply(results, "[[", "coverage"))
  attr(output, "samples") <- dplyr::bind_rows(lapply(results, "[[", "samples"))
  attr(output, "contrast") <- contrast
  skipped <- sum(attr(output, "coverage")$status != "tested")
  if (skipped) message(skipped, " cell type(s) skipped. See the 'coverage' attribute.")
  output
}

cellDEGroup <- function(counts, samples, contrast, paired, min_reps, compare) {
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
  comparison <- list()
  if (status == "tested") {
    selected <- samples[use, ]
    keys <- dplyr::group_by(selected, .data$donor, .data$condition)
    index <- dplyr::group_indices(keys)
    membership <- Matrix::sparseMatrix(i = seq_along(index), j = index, x = 1)
    y <- as.matrix(counts[, selected$bulk_id, drop = FALSE] %*% membership)
    bio <- selected[match(seq_len(max(index)), index), ]
    bio$condition <- factor(bio$condition, contrast)
    bio$donor <- factor(bio$donor)
    formula <- if (paired) ~ donor + condition else ~ condition
    design <- stats::model.matrix(formula, data = bio)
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
      if (compare) {
        comparison <- cellDEComparisons(de, dge, colSums(y), bio, design, formula)
        de <- comparison$de
      }
    }
  }
  samples$used <- use & status == "tested"
  coverage <- data.frame(group = group, reference = contrast[1L], comparison = contrast[2L],
    reference_donors = length(ref), comparison_donors = length(target),
    paired_donors = if (paired) length(pairs) else NA_integer_,
    genes_tested = NROW(de), status = status)
  list(de = de, coverage = coverage, samples = samples,
       methods = comparison$methods, issues = comparison$issues)
}

cellDEComparisons <- function(de, dge, library_sizes, bio, design, formula) {
  fits <- list(
    voom = function() {
      fit <- limma::eBayes(limma::lmFit(limma::voom(dge, design, plot = FALSE), design))
      coef <- ncol(design)
      data.frame(log2fc = fit$coefficients[de$gene_id, coef],
                 p_value = fit$p.value[de$gene_id, coef], row.names = NULL)
    },
    DESeq2 = function() {
      counts <- dge$counts
      if (any(counts > .Machine$integer.max)) {
        stop("Counts exceed the DESeq2 integer limit.", call. = FALSE)
      }
      storage.mode(counts) <- "integer"
      meta <- data.frame(donor = bio$donor, condition = bio$condition,
                         row.names = colnames(counts))
      fit <- DESeq2::DESeqDataSetFromMatrix(counts, meta, formula)
      size_factors <- if (any(rowSums(counts > 0) == ncol(counts))) "ratio" else "poscounts"
      fit <- DESeq2::DESeq(fit, sfType = size_factors, quiet = TRUE,
                           minReplicatesForReplace = Inf)
      result <- DESeq2::results(fit, independentFiltering = FALSE,
                               contrast = c("condition", levels(meta$condition)[2:1]))
      result <- result[de$gene_id, ]
      data.frame(log2fc = result$log2FoldChange, p_value = result$pvalue)
    }
  )
  methods <- list(edgeR = de[c("log2fc", "p_value")])
  problems <- list()
  for (method in names(fits)) {
    methods[[method]] <- tryCatch(fits[[method]](), error = function(e) {
      problems[[method]] <<- data.frame(group = de$group[1L], method = method,
                                       message = conditionMessage(e))
      data.frame(log2fc = rep(NA_real_, nrow(de)), p_value = NA_real_)
    })
  }
  signs <- do.call(cbind, lapply(methods, function(fit) sign(fit$log2fc)))
  available <- do.call(cbind, lapply(methods, function(fit) {
    is.finite(fit$log2fc) & is.finite(fit$p_value)
  }))
  agreement <- rep("different_direction", nrow(de))
  agreement[abs(rowSums(signs)) %in% ncol(signs)] <- "same_direction"
  agreement[rowSums(signs == 0) %in% ncol(signs)] <- "zero_effect"
  agreement[rowSums(available) < ncol(available)] <- "unavailable"
  cpm <- edgeR::cpm(dge$counts, lib.size = library_sizes)
  reference <- bio$condition == levels(bio$condition)[1L]
  de$reference_cpm <- apply(cpm[, reference, drop = FALSE], 1L, stats::median)
  de$comparison_cpm <- apply(cpm[, !reference, drop = FALSE], 1L, stats::median)
  de$reference_detected <- rowSums(dge$counts[, reference, drop = FALSE] > 0)
  de$comparison_detected <- rowSums(dge$counts[, !reference, drop = FALSE] > 0)
  de$agreement <- agreement
  detail <- lapply(names(methods), function(method) {
    result <- methods[[method]]
    data.frame(gene_id = de$gene_id, group = de$group,
               log2fc = result$log2fc, p_value = result$p_value,
               p_adjust = stats::p.adjust(result$p_value, "BH"), method = method)
  })
  list(de = de, methods = dplyr::bind_rows(detail), issues = dplyr::bind_rows(problems))
}
