#' Calculate a correlation with paired measurements
#'
#' Compare two genes in the same TCGA primary tumors, or two numeric columns
#' from a table of paired observations.
#' @param id Two distinct human gene symbols for a TCGA RNA query.
#' @param study TCGA cancer name or code, such as \code{"LUAD"}. See \code{listStudies()}.
#' @param data Optional data frame with one row per independent matched unit.
#'   Tables with a \code{patient} column must use distinct patient IDs among
#'   the complete pairs within each group. Select one gene from a long-form
#'   source table. Use `by = "sample_type"` for multiple sample types.
#' @param x,y Names of the two numeric measurement columns in \code{data}.
#'   Use \code{names(data)} to inspect the column names.
#' @param method Use \code{"spearman"} (default) or \code{"pearson"}.
#' @param by Optional grouping column in \code{data}. Each group is analyzed
#'   separately. Rows with a missing group are counted in \code{missing_group}.
#' @param adjust Optional names of numeric covariates in \code{data}.
#' @param boot Number of bootstrap resamples for grouped or adjusted results
#'   (at least 100). Use \code{set.seed()} to reproduce the intervals.
#' @return A list with \code{summary}, complete pairs in \code{data} and
#'   \code{provenance}. A single unadjusted comparison reports a two-sided
#'   P value. Grouped or adjusted comparisons report interval estimates and
#'   counts of included and excluded rows for each group. When adjusting,
#'   \code{covariates} aligns with the rows of \code{data}.
#' @details TCGA measurements are paired by exact sample ID. Patients with
#'   multiple profiled primary specimens are excluded. The Spearman P value
#'   is asymptotic. Confidence limits from \code{cor.test()} are included
#'   when available for Pearson correlation.
#'   Grouped and adjusted results use percentile bootstrap intervals and
#'   report the status of each estimate. Intervals require at least four
#'   complete pairs plus one per covariate, and at least 90 percent of
#'   bootstrap resamples must yield finite estimates. Both estimates in an
#'   adjusted comparison use the same complete cases. Partial correlation uses
#'   residuals after linear adjustment, with average ranks for Spearman.
#'   Groups are descriptive comparisons. A patient can contribute to multiple
#'   groups and must contribute at most once within each group.
#' @seealso \code{\link{plotCor}()}, \code{\link{genProt}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#gencor}{Online function guide}
#' @examples
#' \donttest{
#' c <- genCor(c("CD274", "STAT1"), study = "LUAD")
#' plotCor(c)
#' x <- genProt("CD274", study = "LUAD")
#' genCor(data = x, x = "rna", y = "protein")
#' }
#' @export
genCor <- function(id = NULL, study = "LUAD", data = NULL, x = NULL, y = NULL,
                   method = c("spearman", "pearson"), by = NULL, adjust = NULL, boot = 1000L) {
  method <- match.arg(method)
  if (is.null(data)) {
    if (!is.null(by) || length(adjust)) {
      stop("Supply paired 'data' to use 'by' or 'adjust'.", call. = FALSE)
    }
    if (!is.character(id) || length(id) != 2L || anyNA(id) ||
        anyDuplicated(toupper(trimws(id)))) {
      stop("Supply two distinct TCGA RNA gene symbols.", call. = FALSE)
    }
    data <- proTcgaRna(id, study)
    x <- names(data)[3L]
    y <- names(data)[4L]
  } else if (!is.null(id)) {
    stop("Choose either 'id' or 'data'.", call. = FALSE)
  }
  if (!is.character(x) || !is.character(y) || length(x) != 1L ||
      length(y) != 1L || identical(x, y)) {
    stop("Choose two distinct measurement columns with 'x' and 'y'.",
         choiceExamples(names(data)), " Run names(data) for all column names.", call. = FALSE)
  }
  proNumericColumns(data, c(x, y))
  gene <- unique(data[["gene"]])
  source <- attr(data, "provenance") %||% list(source = "Provided data")
  if (!is.null(by) || length(adjust)) {
    if (length(gene) > 1L) stop("Select one gene from a long-form table.", call. = FALSE)
    return(proCorGrouped(data, x, y, method, by, adjust, boot, gene, source))
  }
  if (length(gene) > 1L || length(unique(data[["sample_type"]])) > 1L) {
    stop("Select one gene and sample type from a long-form table before computing correlation.",
         call. = FALSE)
  }
  keep <- is.finite(data[[x]]) & is.finite(data[[y]])
  pairs <- proCorPairs(data[keep, , drop = FALSE], x, y)
  if (nrow(pairs) < 3L || length(unique(pairs$x)) < 2L || length(unique(pairs$y)) < 2L) {
    stop("Correlation requires at least three complete pairs and two varying measurements.",
         call. = FALSE)
  }
  test <- stats::cor.test(pairs$x, pairs$y, method = method, exact = FALSE)
  limits <- test$conf.int %||% c(NA_real_, NA_real_)
  summary <- data.frame(x = x, y = y, method = method, estimate = unname(test$estimate),
                        p = test$p.value, lower = limits[1L], upper = limits[2L],
                        pairs = nrow(pairs), excluded = sum(!keep))
  structure(list(summary = summary, data = pairs, gene = gene,
                 provenance = source), class = "genCor")
}

proCorPairs <- function(data, x, y) {
  pairs <- data.frame(x = data[[x]], y = data[[y]])
  for (key in intersect(c("sample", "patient"), names(data))) {
    values <- as.character(data[[key]])
    if (anyNA(values) || any(!nzchar(trimws(values))) || anyDuplicated(values)) {
      stop("Complete pairs must have unique and nonmissing ", key, " IDs within each group.",
           call. = FALSE)
    }
    pairs[[key]] <- values
  }
  pairs
}

proCorGrouped <- function(data, x, y, method, by, adjust, boot, gene, source) {
  if (length(adjust) && !is.character(adjust)) {
    stop("'adjust' must name numeric covariate columns.", call. = FALSE)
  }
  columns <- c(x, y, adjust)
  proNumericColumns(data, columns)
  if (anyDuplicated(c(columns, by))) {
    stop("Measurements, groups and covariates must use distinct columns.", call. = FALSE)
  }
  if (!is.numeric(boot) || is.complex(boot) || length(boot) != 1L || !is.finite(boot) ||
      boot < 100 || boot > .Machine$integer.max || boot %% 1 != 0) {
    stop("'boot' must be a whole number of at least 100.", call. = FALSE)
  }
  group <- rep("All pairs", nrow(data))
  if (!is.null(by)) {
    if (!is.character(by) || length(by) != 1L || is.na(by) || !by %in% names(data) ||
        !is.atomic(data[[by]]) || !is.null(dim(data[[by]]))) {
      stop("'by' must name one grouping column in 'data'.",
           choiceExamples(names(data)), " Run names(data) for all column names.", call. = FALSE)
    }
    group <- trimws(as.character(data[[by]]))
  }
  known <- !is.na(group) & nzchar(group)
  if (!any(known)) stop("No rows have a known group.", call. = FALSE)
  groups <- unique(group[known])
  results <- lapply(groups, function(label) {
    d <- data[which(group == label), , drop = FALSE]
    if (length(unique(stats::na.omit(d[["sample_type"]]))) > 1L) {
      stop("Choose groups that each contain one sample type.", call. = FALSE)
    }
    complete <- Reduce(`&`, lapply(d[columns], is.finite))
    observed <- d[complete, , drop = FALSE]
    pairs <- proCorPairs(observed, x, y)
    pairs$group <- rep(label, nrow(pairs))
    models <- list(Unadjusted = c(x, y))
    if (length(adjust)) models[["Adjusted"]] <- columns
    summary <- do.call(rbind, lapply(names(models), function(model) {
      fit <- proCorBootstrap(as.matrix(observed[models[[model]]]), method, boot)
      data.frame(group = label, model = model, estimate = fit$estimate,
                 lower = fit$lower, upper = fit$upper, pairs = nrow(pairs),
                 excluded = sum(!complete), status = fit$status)
    }))
    list(summary = summary, pairs = pairs, covariates = observed[adjust %||% character()])
  })
  structure(list(summary = do.call(rbind, lapply(results, `[[`, "summary")),
                 data = do.call(rbind, lapply(results, `[[`, "pairs")),
                 covariates = if (length(adjust)) do.call(rbind, lapply(results, `[[`, "covariates")),
                 missing_group = sum(!known), by = by, adjust = adjust,
                 measure = c(x, y), method = method, boot = boot, gene = gene,
                 provenance = source), class = "genCor")
}

proCorBootstrap <- function(data, method, boot) {
  estimate <- proCorEstimate(data, method)
  result <- list(estimate = estimate, lower = NA_real_, upper = NA_real_, status = "ok")
  if (!is.finite(estimate)) {
    result$status <- if (nrow(data) < ncol(data) + 1L) "Too few complete pairs" else
      "Constant measurements or redundant covariates"
    return(result)
  }
  if (nrow(data) < ncol(data) + 2L) {
    result$status <- "Too few pairs for an interval"
    return(result)
  }
  draws <- replicate(boot, {
    rows <- sample.int(nrow(data), replace = TRUE)
    proCorEstimate(data[rows, , drop = FALSE], method)
  })
  valid <- is.finite(draws)
  if (mean(valid) < 0.9) {
    result$status <- "Unstable bootstrap interval"
    return(result)
  }
  interval <- stats::quantile(draws[valid], c(0.025, 0.975), names = FALSE)
  result$lower <- interval[1L]
  result$upper <- interval[2L]
  result
}

proCorEstimate <- function(data, method) {
  if (nrow(data) < ncol(data) + 1L) return(NA_real_)
  if (method == "spearman") data[] <- apply(data, 2L, rank)
  scales <- apply(data, 2L, stats::sd)
  if (any(!is.finite(scales) | scales == 0)) return(NA_real_)
  values <- scale(data, scale = scales)
  measurements <- values[, 1:2, drop = FALSE]
  if (ncol(values) > 2L) {
    fit <- stats::lm.fit(values[, -(1:2), drop = FALSE], measurements)
    if (fit$rank < ncol(values) - 2L) return(NA_real_)
    measurements <- fit$residuals
  }
  if (any(colSums(measurements^2) < .Machine$double.eps * nrow(data))) return(NA_real_)
  stats::cor(measurements[, 1L], measurements[, 2L])
}
