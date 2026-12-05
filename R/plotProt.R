#' Plot paired RNA and protein abundance
#'
#' @param x A table from \code{genProt()} containing RNA measurements.
#' @return A ggplot object for display, styling or export.
#' @details Each point is one sample with both measurements. Panels show one
#'   gene and sample type, with the number of paired samples over the number
#'   available in the source table. Spearman rho is descriptive and is shown
#'   when at least three paired samples are available and both measures vary.
#' @seealso \code{\link{genProt}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#plotprot}{Online function guide}
#' @examples
#' \donttest{
#' plotProt(genProt("CD274"))
#' }
#' @export
plotProt <- function(x) {
  fields <- c("gene", "sample", "sample_type", "rna", "protein")
  source <- attr(x, "provenance")
  if (!is.data.frame(x) || !nrow(x) || !all(fields %in% names(x)) ||
      !is.numeric(x$rna) || !is.numeric(x$protein) ||
      anyNA(x[c("gene", "sample", "sample_type")]) || anyDuplicated(x[c("gene", "sample")])) {
    stop("Supply a sample table from genProt() with RNA measurements.", call. = FALSE)
  }
  x$paired <- is.finite(x$rna) & is.finite(x$protein)
  types <- unique(x$sample_type)
  x$panel <- if (length(types) > 1L) paste(x$gene, x$sample_type, sep = "\n") else x$gene
  panels <- unique(x$panel)
  labels <- vapply(panels, function(panel) {
    group <- x[x$panel == panel, , drop = FALSE]
    paired <- group[group$paired, , drop = FALSE]
    label <- sprintf("%s\n%d/%d samples paired", panel, nrow(paired), nrow(group))
    if (nrow(paired) >= 3L && length(unique(paired$rna)) > 1L &&
        length(unique(paired$protein)) > 1L) {
      rho <- stats::cor(paired$rna, paired$protein, method = "spearman")
      label <- paste0(label, sprintf(" | \u03c1 = %.2f", rho))
    }
    label
  }, character(1L), USE.NAMES = FALSE)
  x$panel <- factor(x$panel, levels = panels, labels = labels)
  ggplot2::ggplot(x[x$paired, ], ggplot2::aes(.data$rna, .data$protein)) +
    ggplot2::geom_point(colour = "#236079", alpha = 0.65, size = 1.35) +
    ggplot2::facet_wrap(ggplot2::vars(.data$panel), scales = "free", drop = FALSE) +
    ggplot2::labs(title = "RNA and protein in the same samples",
                  subtitle = if (length(source$cohort))
                    paste(c("CPTAC", source$cohort, if (length(types) == 1L) types), collapse = " | "),
                  x = paste0("RNA (", source$rna_unit %||% "source scale", ")"),
                  y = paste0("Protein (", source$protein_unit %||% "source scale", ")")) +
    plotEvidenceTheme() +
    ggplot2::theme(strip.text = ggplot2::element_text(lineheight = 1.15, hjust = 0),
                   panel.spacing = grid::unit(11, "pt"))
}
