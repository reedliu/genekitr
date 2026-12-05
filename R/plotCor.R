#' Plot paired measurements and their correlation
#'
#' @param x A result from \code{genCor()}.
#' @param log Display \code{log2(value + 1)} on both axes. The default uses
#'   it for nonnegative TCGA Spearman results. Correlation statistics
#'   refer to the measurements supplied to \code{genCor()}.
#' @return An editable ggplot object. Each point is one complete pair.
#' @seealso \code{\link{genCor}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#plotcor}{Online function guide}
#' @export
plotCor <- function(x, log = NULL) {
  if (!inherits(x, "genCor")) stop("Supply a result from genCor().", call. = FALSE)
  s <- x$summary
  source <- x$provenance
  label <- if (s$method == "spearman") "Spearman rho" else "Pearson r"
  p_label <- if (s$p == 0) "P < 2.2e-308" else paste("P =", sprintf("%.2g", s$p))
  labels <- c(s$x, s$y)
  title <- paste(s$x, "and", s$y)
  tcga <- identical(source$source, "cBioPortal TCGA PanCancer Atlas")
  valid_log <- all(x$data$x >= 0 & x$data$y >= 0)
  if (is.null(log)) log <- tcga && s$method == "spearman" && valid_log
  if (!is.logical(log) || length(log) != 1L || is.na(log) || (log && !valid_log)) {
    stop("Use a logical 'log' setting and nonnegative measurements for log axes.", call. = FALSE)
  }
  if (tcga) {
    labels <- paste(labels, "(batch-normalized RSEM)")
  } else if (all(c("rna_unit", "protein_unit") %in% names(source))) {
    units <- c(rna = source$rna_unit, protein = source$protein_unit)
    assays <- c(rna = "RNA", protein = "Protein")
    known <- labels %in% names(units)
    labels[known] <- paste0(assays[labels[known]], " (", units[labels[known]], ")")
    if (all(known) && length(x$gene) == 1L && !is.na(x$gene)) {
      title <- paste(x$gene, "RNA and protein")
    }
  }
  pairs <- x$data
  if (log) {
    pairs[c("x", "y")] <- lapply(pairs[c("x", "y")], function(z) log1p(z) / log(2))
    labels <- paste0("log2(", labels, " + 1)")
  }
  scale_note <- if (log && s$method == "pearson") " (original scale)" else ""
  stat <- sprintf("%s = %.2f%s  |  n = %d  |  %s", label, s$estimate, scale_note, s$pairs, p_label)
  ggplot2::ggplot(pairs, ggplot2::aes(.data$x, .data$y)) +
    ggplot2::geom_point(colour = "#236079", alpha = 0.48, size = 1.45) +
    ggplot2::labs(title = title, subtitle = stat,
                  x = labels[1L], y = labels[2L],
                  caption = source$label %||% paste(c(source$source, source$study), collapse = " | ")) +
    plotEvidenceTheme()
}
