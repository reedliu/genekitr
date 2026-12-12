#' Plot tissue protein abundance or paired RNA and protein
#'
#' @param x A normal tissue, disease contrast or paired CPTAC table from \code{genProt()}.
#' @return A ggplot object for display, styling or export.
#' @details Each point is one sample with both measurements. Panels show one
#'   gene and sample type, with the number of paired samples over the number
#'   available in the source table. Spearman rho is descriptive and is shown
#'   when at least three paired samples are available and both measures vary.
#'   Normal tissue plots show the source protein abundance in each tissue.
#'   Missing values are marked NA. Mouse panels keep protein groups separate.
#'   Disease contrasts show published effects centered at zero.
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
  if (identical(source$output, "contrast")) return(plotProtContrast(x, source))
  if (identical(source$study, "normal")) return(plotProtNormal(x, source))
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
      label <- paste0(label, sprintf(" | Spearman rho = %.2f", rho))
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

plotProtContrast <- function(x, source) {
  if (!nrow(x)) stop("No reported protein contrasts to plot.", call. = FALSE)
  x$label <- if ("stage" %in% names(x)) paste(x$tissue, x$stage, sep = " | ") else x$comparison
  x$panel <- ifelse(is.na(x$gene), x$ensembl, x$gene)
  if ("protein_id" %in% names(x)) x$panel <- paste(x$panel, x$protein_id, sep = " | ")
  ggplot2::ggplot(x, ggplot2::aes(.data$effect, .data$label)) +
    ggplot2::geom_vline(xintercept = 0, colour = "#B3BEC6", linewidth = 0.35) +
    ggplot2::geom_point(colour = "#236079", size = 2) +
    ggplot2::facet_wrap(ggplot2::vars(.data$panel), scales = "free_y") +
    ggplot2::labs(title = "Protein abundance contrasts", subtitle = source$source,
                  x = source$effect_unit, y = NULL) +
    plotEvidenceTheme()
}

plotProtNormal <- function(x, source) {
  if (!is.data.frame(x) || !nrow(x) || !all(c("gene", "tissue", "protein") %in% names(x)) ||
      !is.numeric(x$protein) || anyNA(x$tissue)) {
    stop("Supply a normal tissue table from genProt().", call. = FALSE)
  }
  identifier <- x$protein_id %||% x$ensembl %||% rep(NA_character_, nrow(x))
  x$panel <- ifelse(is.na(identifier), x$gene,
                    ifelse(is.na(x$gene), identifier, paste(x$gene, identifier, sep = " | ")))
  x$panel <- factor(x$panel, levels = unique(x$panel))
  x$tissue <- factor(x$tissue, levels = rev(sort(unique(x$tissue))))
  measured <- is.finite(x$protein)
  ggplot2::ggplot(x, ggplot2::aes(y = .data$tissue)) +
    ggplot2::geom_point(data = x[measured, , drop = FALSE], ggplot2::aes(x = .data$protein),
                        colour = "#236079", size = 2) +
    ggplot2::geom_text(data = x[!measured, , drop = FALSE], x = Inf, label = "NA",
                       hjust = 1.2, size = 2.8, colour = "#627786") +
    ggplot2::facet_wrap(ggplot2::vars(.data$panel), scales = "free_x") +
    ggplot2::labs(title = "Protein abundance in normal tissues",
                  subtitle = source$source, x = source$protein_unit, y = NULL) +
    plotEvidenceTheme()
}
