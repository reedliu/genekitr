#' Calculate a correlation with paired measurements
#'
#' Compare two genes in the same TCGA primary tumors, or two numeric columns
#' from a table of paired observations.
#' @param id Two distinct human gene symbols for a TCGA RNA query.
#' @param study TCGA cancer code, such as \code{"LUAD"}.
#' @param data Optional data frame with one row per independent matched unit.
#'   Tables with a \code{patient} column must use distinct patient IDs among
#'   the complete pairs. Select one gene and sample type before passing a
#'   long-form source table.
#' @param x,y Names of the two measurement columns when supplying \code{data}.
#' @param method Use \code{"spearman"} (default) or \code{"pearson"}.
#' @return A list with \code{summary} (estimate, two-sided P value and
#'   included and excluded counts), \code{data} (complete pairs) and
#'   \code{provenance}.
#' @details TCGA measurements are paired by exact sample ID. Patients with
#'   multiple profiled primary specimens are excluded. The Spearman P value
#'   is asymptotic. Confidence limits from \code{cor.test()} are included
#'   when available for Pearson correlation.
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
                   method = c("spearman", "pearson")) {
  method <- match.arg(method)
  if (is.null(data)) {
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
  if (length(x) != 1L || length(y) != 1L || identical(x, y)) {
    stop("Choose two distinct measurement columns with 'x' and 'y'.", call. = FALSE)
  }
  proNumericColumns(data, c(x, y))
  gene <- unique(data[["gene"]])
  if (length(gene) > 1L || length(unique(data[["sample_type"]])) > 1L) {
    stop("Select one gene and sample type from a long-form table before computing correlation.",
         call. = FALSE)
  }
  keep <- is.finite(data[[x]]) & is.finite(data[[y]])
  pairs <- data.frame(x = data[[x]][keep], y = data[[y]][keep])
  keys <- intersect(c("sample", "patient"), names(data))
  for (key in keys) {
    values <- as.character(data[[key]][keep])
    if (anyNA(values) || any(!nzchar(trimws(values))) || anyDuplicated(values)) {
      stop("Complete pairs must have unique and nonmissing ", key, " IDs.", call. = FALSE)
    }
    pairs[[key]] <- values
  }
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
                 provenance = attr(data, "provenance") %||% list(source = "Provided data")),
            class = "genCor")
}
