#' Plot colocalisation support by gene and tissue
#'
#' @param x A \code{genColoc()} data frame.
#' @param n Maximum number of credible-set pairs, ranked by H4.
#' @return A ggplot object. The point area represents the number of overlapping
#'   variants. Each row retains its GWAS and molecular QTL pairing.
#' @seealso \code{\link{genColoc}()}\cr
#'   \href{https://reedliu.github.io/genekitr/variants.html#plotcoloc}{Online function guide}
#' @export
plotColoc <- function(x, n = 12L) {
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
  label <- paste(x$gene, x$tissue, x$qtl, sep = " \u00b7 ")
  if (length(unique(x$gwas_study)) > 1L) label <- paste0(label, "\n", x$gwas_study)
  if (!is.null(x$qtl_project) && anyDuplicated(label)) label <- paste0(label, "\n", x$qtl_project)
  keys <- as.character(seq_len(nrow(x)))
  x$plot_row <- factor(keys, levels = rev(keys))
  labels <- stats::setNames(stringr::str_wrap(label, width = 42), keys)
  ggplot2::ggplot(x, ggplot2::aes(y = .data$plot_row, x = .data$h4)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$h4, yend = .data$plot_row),
                         colour = "#BACAD4", linewidth = 0.45) +
    ggplot2::geom_point(ggplot2::aes(size = .data$shared_variants), colour = "#176681") +
    ggplot2::scale_x_continuous(breaks = seq(0, 1, 0.25), limits = c(0, 1),
                                expand = ggplot2::expansion(mult = c(0, 0.04))) +
    ggplot2::scale_y_discrete(labels = labels) +
    ggplot2::scale_size_area(name = "Shared variants", max_size = 5,
                            breaks = evidenceCountBreaks(x$shared_variants)) +
    ggplot2::labs(title = if (length(title) == 1L) title else "GWAS and molecular QTLs",
                  x = "COLOC-PIP H4", y = NULL) +
    plotEvidenceTheme() +
    ggplot2::theme(axis.ticks.y = ggplot2::element_blank())
}

evidenceCountBreaks <- function(counts) {
  values <- sort(unique(counts))
  if (length(values) <= 4L) return(values)
  unique(round(stats::quantile(values, probs = seq(0, 1, length.out = 4), names = FALSE)))
}
