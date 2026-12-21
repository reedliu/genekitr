#' Compare single-cell conditions by biological replicate
#'
#' Fit edgeR quasi-likelihood models to \code{cellBulk()} counts by cell type.
#' @param x A Seurat object, SingleCellExperiment, count matrix, or the result
#'   from \code{cellBulk()} with condition metadata.
#' @param contrast Two conditions in the order reference, comparison. With
#'   exactly two conditions, a recognized control label can set the reference.
#' @param paired Set \code{TRUE} to use complete donor pairs or \code{FALSE}
#'   for independent groups. By default, shared donor sets use a paired model,
#'   disjoint sets use independent groups, and partial overlap needs a choice.
#' @param min_reps Minimum eligible donors per condition or complete donor
#'   pairs. The default is two.
#' @param compare Set \code{TRUE} to also fit limma-voom and DESeq2 on the
#'   same donor libraries, design and prefiltered genes.
#' @param ... Arguments such as `sample`, `cell`, `condition` or `donor`
#'   passed to \code{cellBulk()} when supplying single-cell data directly.
#' @param adjust Optional numeric or categorical sample metadata column names
#'   for adjustment. For a \code{cellBulk()} result, first retain these columns
#'   with \code{cellBulk(adjust = ...)}.
#' @param cells Optional two cell types in the order reference, comparison.
#'   Tests whether the condition effect differs between these two types.
#'
#' @return A data frame of all tested genes with \code{gene_id}, \code{group}
#'   (cell type), \code{log2fc}, \code{p_value}, \code{p_adjust} and \code{stat}.
#'   \code{stat} is the signed square root of the quasi-likelihood F statistic.
#'   The \code{coverage} attribute records donor counts, tested genes and skipped
#'   cell types. The \code{samples} attribute identifies the included and excluded
#'   sample-level libraries. The `contrast`, `paired` and `columns`
#'   attributes record the contrast, design and resolved metadata columns.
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
#'   With \code{adjust}, use \code{attr(de, "design")} to see retained or
#'   absorbed covariates. Libraries with missing covariates are marked in the
#'   sample table. Donor-constant terms are absorbed by the donor effect in a
#'   paired model. Unestimable designs are reported in the coverage table.
#'   With \code{cells}, use donors with both types in the same eligible sample.
#'   Normalize separately by type, filter genes expressed in both types, and
#'   fit limma on the within-donor difference of TMM log2 CPM (prior count 2).
#'   A positive \code{log2fc} means the condition effect is more positive in
#'   the second cell type. \code{stat} is the moderated t statistic and
#'   \code{ci_low} and \code{ci_high} give a 95 percent confidence interval.
#'   Use \code{compare = FALSE} for this mode.
#'   Supply the complete table and a gene-set collection to \code{cellEnrich()}.
#' @seealso \code{\link{cellBulk}()}, \code{\link{cellEnrich}()} \cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#cellde}{Online function guide}
#' @export
cellDE <- function(x, contrast = NULL, paired = NULL, min_reps = 2L, compare = FALSE, ...,
                   adjust = NULL, cells = NULL) {
  direct <- !inherits(x, "genekitr_cell_bulk")
  if (direct) {
    x <- cellBulk(x, ..., adjust = adjust)
  } else if (length(list(...))) {
    stop("Set metadata columns and aggregation options in the cellBulk() call.", call. = FALSE)
  }
  if (!identical(x$samples$bulk_id, colnames(x$counts))) {
    stop("The sample table must match the count columns. Use the result from cellBulk().",
         call. = FALSE)
  }
  covariates <- NULL
  if (length(adjust)) {
    cellDECheckAdjust(adjust, names(x$covariates), "cellBulk(adjust = ...)")
    covariates <- x$covariates[x$samples$bulk_id, adjust, drop = FALSE]
  }
  if (!is.null(cells)) {
    available <- unique(x$samples$cell_type)
    if (!is.character(cells) || length(cells) != 2L || anyNA(cells) ||
        anyDuplicated(cells) || !all(cells %in% available)) {
      stop("Set cells = c(reference, comparison). Cell types: ",
           paste(dQuote(available, q = FALSE), collapse = ", "), ".", call. = FALSE)
    }
    keep <- x$samples$cell_type %in% cells
    x$samples <- x$samples[keep, , drop = FALSE]
    if (length(adjust)) covariates <- covariates[keep, , drop = FALSE]
  }
  automatic <- is.null(contrast) || is.null(paired)
  contrast <- cellDEContrast(x$samples$condition, contrast)
  if (is.null(paired)) paired <- cellDEPaired(x$samples, contrast)
  if (!is.logical(paired) || length(paired) != 1L || is.na(paired)) {
    stop("'paired' must be TRUE, FALSE or NULL for automatic design selection.", call. = FALSE)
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
  if (!is.null(cells)) {
    if (compare) stop("Use compare = FALSE for a cell-type interaction.", call. = FALSE)
    return(cellDEInteraction(x, contrast, paired, min_reps, cells, covariates))
  }
  if (compare) {
    packages <- c("limma", "DESeq2")
    missing <- packages[!vapply(packages, requireNamespace, logical(1L), quietly = TRUE)]
    if (length(missing)) {
      stop("Install comparison methods with BiocManager::install(c(",
           paste(dQuote(missing, q = FALSE), collapse = ", "), ")).", call. = FALSE)
    }
  }
  if (automatic || direct) {
    design <- if (paired) "paired donors" else "independent donors"
    if (!is.null(x$columns) && is.null(x$columns$donor)) design <- paste0(design, " using sample IDs")
    message("cellDE: ", contrast[2L], " vs ", contrast[1L], " (", design, ").")
  }
  by_cell <- split(seq_len(nrow(x$samples)), x$samples$cell_type)
  results <- lapply(by_cell, function(i) {
    cellDEGroup(x$counts, x$samples[i, ], contrast, paired, min_reps, compare,
                if (length(adjust)) covariates[i, , drop = FALSE])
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
  attr(output, "paired") <- paired
  attr(output, "columns") <- x$columns
  if (length(adjust)) attr(output, "design") <- lapply(results, "[[", "design")
  skipped <- sum(attr(output, "coverage")$status != "tested")
  if (skipped) message(skipped, " cell type(s) skipped. See the 'coverage' attribute.")
  output
}

cellDEContrast <- function(condition, contrast) {
  available <- unique(condition[!is.na(condition) & nzchar(condition)])
  if (!length(available)) {
    stop("No condition labels found. Set condition = \"your_metadata_column\" in cellDE() or cellBulk().",
         call. = FALSE)
  }
  if (is.null(contrast) && length(available) == 2L) {
    controls <- c("reference", "control", "ctrl", "untreated", "unstimulated", "vehicle", "mock",
                  "baseline", "pretreatment", "pre", "none", "sham", "healthy", "wildtype", "wt")
    reference <- tolower(gsub("[^[:alnum:]]", "", available)) %in% controls
    if (sum(reference) == 1L) return(c(available[reference], available[!reference]))
  }
  if (!is.character(contrast) || length(contrast) != 2L || anyNA(contrast) ||
      anyDuplicated(contrast) || !all(contrast %in% available)) {
    stop("Set contrast = c(reference, comparison). Conditions: ",
         paste(dQuote(available, q = FALSE), collapse = ", "), ".", call. = FALSE)
  }
  contrast
}

cellDEPaired <- function(samples, contrast) {
  reference <- unique(samples$donor[samples$condition %in% contrast[1L]])
  comparison <- unique(samples$donor[samples$condition %in% contrast[2L]])
  shared <- intersect(reference, comparison)
  if (!length(shared)) return(FALSE)
  if (setequal(reference, comparison)) return(TRUE)
  stop(length(shared), " donor(s) appear in both conditions. Set paired = TRUE to use complete pairs, ",
       "or select independent donors before running cellDE().", call. = FALSE)
}

cellDEGroup <- function(counts, samples, contrast, paired, min_reps, compare, covariates) {
  use <- samples$included & samples$condition %in% contrast
  if (!is.null(covariates)) {
    samples$missing_covariate <- !stats::complete.cases(covariates)
    use <- use & !samples$missing_covariate
  }
  group <- samples$cell_type[1L]
  replicates <- cellDEReplicates(samples, use, contrast, paired, min_reps, group)
  use <- replicates$use
  status <- replicates$coverage$status
  de <- NULL
  comparison <- list()
  model <- NULL
  if (status == "tested") {
    pseudo <- cellDEPool(counts, samples, use, covariates)
    model <- cellDEDesign(pseudo$bio, contrast, paired, pseudo$covariates)
    status <- model$status
  }
  if (status == "tested") {
    y <- pseudo$counts
    bio <- model$bio
    design <- model$matrix
    dge <- edgeR::DGEList(counts = y)
    keep <- edgeR::filterByExpr(dge, group = bio$condition)
    if (!any(keep)) {
      status <- "no_expressed_genes"
    } else {
      dge <- cellDENormalize(dge[keep, , keep.lib.sizes = FALSE])
      dge <- edgeR::estimateDisp(dge, design)
      fit <- edgeR::glmQLFit(dge, design)
      table <- edgeR::glmQLFTest(fit, coef = ncol(design))$table
      de <- data.frame(gene_id = rownames(table), group = group, log2fc = table$logFC,
        p_value = table$PValue, p_adjust = stats::p.adjust(table$PValue, method = "BH"),
        stat = sign(table$logFC) * sqrt(table$F), row.names = NULL)
      if (compare) {
        comparison <- cellDEComparisons(de, dge, colSums(y), bio, design, model$formula)
        de <- comparison$de
      }
    }
  }
  samples$used <- use & status == "tested"
  coverage <- replicates$coverage
  coverage$genes_tested <- NROW(de)
  coverage$status <- status
  list(de = de, coverage = coverage, samples = samples,
       methods = comparison$methods, issues = comparison$issues, design = model$terms)
}

cellDEReplicates <- function(samples, use, contrast, paired, min_reps, group) {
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
  list(use = use, coverage = data.frame(group = group, reference = contrast[1L],
    comparison = contrast[2L], reference_donors = length(ref), comparison_donors = length(target),
    paired_donors = if (paired) length(pairs) else NA_integer_, genes_tested = 0L, status = status))
}

cellDECheckAdjust <- function(adjust, available, source) {
  if (!is.character(adjust) || anyNA(adjust) || any(!nzchar(adjust)) || anyDuplicated(adjust)) {
    stop("'adjust' must contain unique, non-blank metadata column names.", call. = FALSE)
  }
  absent <- setdiff(adjust, available)
  if (length(absent)) {
    stop("Covariates missing from ", source, ": ", paste(absent, collapse = ", "), ".", call. = FALSE)
  }
}

cellDEPool <- function(counts, samples, use, covariates) {
  selected <- samples[use, , drop = FALSE]
  keys <- dplyr::group_by(selected, .data$donor, .data$condition)
  index <- dplyr::group_indices(keys)
  first <- match(seq_len(max(index)), index)
  membership <- Matrix::sparseMatrix(i = seq_along(index), j = index, x = 1)
  y <- as.matrix(counts[, selected$bulk_id, drop = FALSE] %*% membership)
  if (!is.null(covariates)) {
    covariates <- covariates[use, , drop = FALSE]
    # Different values cannot describe the same pooled donor-condition library.
    conflicts <- vapply(covariates, function(value) any(value != value[first[index]]), logical(1L))
    covariates <- covariates[first, , drop = FALSE]
    attr(covariates, "conflicts") <- names(conflicts)[conflicts]
  }
  list(counts = y, bio = selected[first, , drop = FALSE], covariates = covariates)
}

cellDEDesign <- function(bio, contrast, paired, covariates) {
  bio$condition <- factor(bio$condition, contrast)
  stats::contrasts(bio$condition) <- stats::contr.treatment(contrast)
  bio$donor <- factor(bio$donor)
  terms <- NULL
  if (!is.null(covariates)) {
    terms <- data.frame(covariate = names(covariates), status = "included")
    conflicts <- attr(covariates, "conflicts")
    if (length(conflicts)) {
      terms$status[terms$covariate %in% conflicts] <- "conflicting_values"
      return(list(status = "conflicting_covariates", terms = terms))
    }
    for (i in seq_along(covariates)) {
      value <- covariates[[i]]
      if (length(unique(value)) < 2L) {
        terms$status[i] <- "constant"
      } else if (paired && all(vapply(split(value, bio$donor), function(x) {
        length(unique(x)) == 1L
      }, logical(1L)))) {
        terms$status[i] <- "absorbed_by_donor"
      } else {
        bio[[paste0("covariate", i)]] <- if (is.numeric(value)) as.numeric(scale(value)) else factor(value)
      }
    }
  }
  added <- names(bio)[grepl("^covariate[0-9]+$", names(bio))]
  formula <- stats::reformulate(c(if (paired) "donor", added, "condition"))
  matrix <- stats::model.matrix(formula, data = bio)
  status <- if (qr(matrix)$rank < ncol(matrix)) {
    "confounded_design"
  } else if (nrow(matrix) <= ncol(matrix)) {
    "no_residual_df"
  } else {
    "tested"
  }
  list(status = status, terms = terms, bio = bio, formula = formula, matrix = matrix)
}

cellDENormalize <- function(dge) {
  if ("normLibSizes" %in% getNamespaceExports("edgeR")) edgeR::normLibSizes(dge)
  else edgeR::calcNormFactors(dge)
}

cellDEInteraction <- function(x, contrast, paired, min_reps, cells, covariates) {
  if (!requireNamespace("limma", quietly = TRUE)) {
    stop("Install limma with BiocManager::install('limma') for cell-type interactions.", call. = FALSE)
  }
  samples <- x$samples
  use <- samples$included & samples$condition %in% contrast
  if (!is.null(covariates)) {
    samples$missing_covariate <- !stats::complete.cases(covariates)
    use <- use & !samples$missing_covariate
  }
  shared <- Reduce(intersect, lapply(cells, function(cell) {
    samples$sample[use & samples$cell_type == cell]
  }))
  samples$matched_cell_types <- samples$sample %in% shared
  group <- paste(cells[2L], "vs", cells[1L])
  replicates <- cellDEReplicates(samples, use & samples$matched_cell_types,
                                 contrast, paired, min_reps, group)
  use <- replicates$use
  coverage <- replicates$coverage
  output <- data.frame(gene_id = character(), group = character(), log2fc = numeric(),
                       p_value = numeric(), p_adjust = numeric(), stat = numeric(),
                       ci_low = numeric(), ci_high = numeric())
  model <- NULL
  if (coverage$status == "tested") {
    pooled <- lapply(cells, function(cell) {
      cellDEPool(x$counts, samples, use & samples$cell_type == cell, covariates)
    })
    bio <- pooled[[1L]]$bio
    model <- cellDEDesign(bio, contrast, paired, pooled[[1L]]$covariates)
    coverage$status <- model$status
  }
  if (coverage$status == "tested") {
    dge <- lapply(pooled, function(p) edgeR::DGEList(p$counts))
    keep <- Reduce("&", lapply(dge, edgeR::filterByExpr, group = model$bio$condition))
    if (any(keep)) {
      values <- lapply(dge, function(y) {
        edgeR::cpm(cellDENormalize(y), log = TRUE, prior.count = 2)[keep, , drop = FALSE]
      })
      fit <- limma::eBayes(limma::lmFit(values[[2L]] - values[[1L]], model$matrix))
      tab <- limma::topTable(fit, coef = ncol(model$matrix), number = Inf, sort.by = "none",
                             confint = 0.95)
      output <- data.frame(gene_id = rownames(tab), group = group, log2fc = tab$logFC,
        p_value = tab$P.Value, p_adjust = tab$adj.P.Val, stat = tab$t,
        ci_low = tab$CI.L, ci_high = tab$CI.R, row.names = NULL)
      coverage$genes_tested <- nrow(output)
    } else {
      coverage$status <- "no_expressed_genes"
    }
  }
  samples$used <- use & coverage$status == "tested"
  attr(output, "coverage") <- coverage
  attr(output, "samples") <- samples
  attr(output, "contrast") <- contrast
  attr(output, "paired") <- paired
  attr(output, "columns") <- x$columns
  attr(output, "cells") <- cells
  if (!is.null(covariates)) attr(output, "design") <- stats::setNames(list(model$terms), group)
  if (coverage$status != "tested") {
    message("Cell-type interaction skipped. See the 'coverage' attribute.")
  }
  output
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
      meta <- bio[, all.vars(formula), drop = FALSE]
      rownames(meta) <- colnames(counts)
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
