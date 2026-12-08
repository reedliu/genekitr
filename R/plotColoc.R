#' Plot colocalisation support by gene and tissue
#'
#' @param x A \code{genColoc()} data frame.
#' @param n Maximum number of credible-set pairs, ranked by H4.
#' @param phewas Optional selected rows from \code{genPhewas(..., output = "full")}.
#'   Supply the reported cohort estimates for the phenotype of interest.
#' @param eqtl Optional selected rows from \code{genQtl(..., output = "full")}.
#'   Supply tissue effect estimates for the query variant.
#' @param phenotype_map Optional data frame with \code{cohort}, \code{phenotype_id}
#'   and \code{gwas_study} columns. Provide independently verified phenotype
#'   correspondences when the PheWAS and GWAS labels differ.
#' @return A ggplot or an editable patchwork figure. Each H4 row retains its GWAS
#'   and molecular QTL pairing. Optional panels show cohort log odds with Wald
#'   intervals and signed tissue eQTL estimates on their respective scales.
#' @details PheWAS and GWAS phenotype labels must agree after case and whitespace
#'   normalisation or be linked through \code{phenotype_map}. Compare the
#'   original phenotype definitions before interpreting the plot. GRCh37 cohort
#'   records are verified against GRCh38 using dbSNP placements. For older saved
#'   results with insufficient placement metadata, this can require internet access.
#' @seealso \code{\link{genColoc}()}\cr
#'   \href{https://reedliu.github.io/genekitr/variants.html#plotcoloc}{Online function guide}
#' @export
plotColoc <- function(x, n = 12L, phewas = NULL, eqtl = NULL, phenotype_map = NULL) {
  columns <- c("gene", "tissue", "qtl", "phenotype", "gwas_study", "h4", "shared_variants")
  if (!is.data.frame(x) || !all(columns %in% names(x)) ||
      !is.numeric(x$h4) || !is.numeric(x$shared_variants)) {
    stop("Supply a genColoc() table.", call. = FALSE)
  }
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1 || n != floor(n)) {
    stop("'n' must be a positive whole number or Inf.", call. = FALSE)
  }
  x <- x[is.finite(x$h4) & x$h4 >= 0 & x$h4 <= 1 &
           is.finite(x$shared_variants) & x$shared_variants > 0, , drop = FALSE]
  if (!nrow(x)) stop("No reported H4 values to plot.", call. = FALSE)
  x <- utils::head(x[order(-x$h4, -x$shared_variants, x$gene), , drop = FALSE], n)
  title <- unique(x$phenotype)
  label <- paste0(stringr::str_wrap(paste(x$gene, x$tissue, sep = "  |  "), width = 32),
                  "\n", x$shared_variants, " shared variants")
  if (length(unique(x$gwas_study)) > 1L) label <- paste0(label, "\n", x$gwas_study)
  if (!is.null(x$qtl_project) && anyDuplicated(label)) label <- paste0(label, "\n", x$qtl_project)
  keys <- as.character(seq_len(nrow(x)))
  x$plot_row <- factor(keys, levels = rev(keys))
  labels <- stats::setNames(label, keys)
  x$value <- sprintf("%.3f", x$h4)
  p <- ggplot2::ggplot(x, ggplot2::aes(y = .data$plot_row, x = .data$h4)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$h4, yend = .data$plot_row),
                         colour = "#BACAD4", linewidth = 0.45) +
    ggplot2::geom_point(colour = "#176681", size = 3) +
    ggplot2::geom_text(ggplot2::aes(label = .data$value), nudge_x = 0.03,
                       hjust = 0, size = 3, colour = "#26343F") +
    ggplot2::scale_x_continuous(breaks = seq(0, 1, 0.25), limits = c(0, 1.11),
                                expand = ggplot2::expansion(mult = c(0, 0.15))) +
    ggplot2::scale_y_discrete(labels = labels) +
    ggplot2::labs(title = if (length(title) == 1L) title else "GWAS and molecular QTLs",
                  subtitle = if (length(unique(x$gwas_study)) == 1L) unique(x$gwas_study),
                  x = "COLOC-PIP H4", y = NULL) +
    evidencePanelTheme() +
    ggplot2::theme(legend.position = "none", panel.grid.major.y = ggplot2::element_blank())
  if (is.null(phewas) && is.null(eqtl)) return(p)
  colocEvidencePanels(p, x, phewas, eqtl, phenotype_map)
}

evidenceCountBreaks <- function(counts) {
  values <- sort(unique(counts))
  if (length(values) <= 4L) return(values)
  unique(round(stats::quantile(values, probs = seq(0, 1, length.out = 4), names = FALSE)))
}
