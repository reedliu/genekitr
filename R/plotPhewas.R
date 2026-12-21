#' Plot reported phenotype associations by cohort
#'
#' @param x A data frame from \code{genPhewas()} for one rsID. For a
#'   multiallelic rsID, subset to one allele pair before plotting.
#' @param n Number of top phenotypes per cohort. Use \code{Inf} for all.
#' @return A ggplot object with one point per phenotype, ranked within each
#'   cohort by its source P value. Cohorts share the horizontal scale.
#' @details Rows with missing or flagged P values are excluded. The plot
#'   shows association strength. Use \code{beta} and \code{effect_allele}
#'   in the original table to read effect direction.
#' @seealso \code{\link{genPhewas}()}\cr
#'   \href{https://reedliu.github.io/genekitr/variants.html#plotphewas}{Online function guide}
#' @examples
#' \dontrun{
#' plotPhewas(genPhewas("rs174546"), n = 8)
#' }
#' @export
plotPhewas <- function(x, n = 10L) {
  columns <- c("rsid", "variant", "cohort", "effect_allele", "phenotype_id",
               "trait", "neg_log10_p", "status")
  if (!is.data.frame(x) || !all(columns %in% names(x)) || !is.numeric(x$neg_log10_p)) {
    stop("Supply a genPhewas() table.", call. = FALSE)
  }
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1 || n != floor(n)) {
    stop("`n` must be a positive whole number or Inf.", call. = FALSE)
  }
  cohorts <- unique(x$cohort)
  x <- x[x$status %in% "reported", , drop = FALSE]
  if (!nrow(x)) stop("No reported phenotype associations are available to plot.", call. = FALSE)
  if (any(!is.finite(x$neg_log10_p) | x$neg_log10_p < 0) ||
      anyNA(x$rsid) || anyNA(x$variant) || anyNA(x$cohort)) {
    stop("Reported rows must contain valid variant and P value information.", call. = FALSE)
  }
  alleles <- sub("^[^:]+:[^:]+:", "", x$variant)
  if (length(unique(x$rsid)) != 1L || length(unique(alleles)) != 1L ||
      anyDuplicated(unique(x[c("cohort", "variant")])$cohort)) {
    stop("Subset to one rsID and one allele pair before plotting.", call. = FALSE)
  }

  x <- x[order(match(x$cohort, cohorts), -x$neg_log10_p, x$phenotype_id), , drop = FALSE]
  rank <- stats::ave(seq_len(nrow(x)), x$cohort, FUN = seq_along)
  x <- x[rank <= n, , drop = FALSE]
  keys <- as.character(seq_len(nrow(x)))
  trait <- ifelse(is.na(x$trait) | !nzchar(x$trait), x$phenotype_id, x$trait)
  labels <- stats::setNames(stringr::str_wrap(trait, width = 38), keys)
  x$key <- factor(keys, levels = rev(keys))
  allele_label <- ifelse(is.na(x$effect_allele), "", paste0(" \u00b7 effect allele ", x$effect_allele))
  panels <- paste0(x$cohort, " \u00b7 ", x$variant, allele_label)
  x$panel <- factor(panels, levels = unique(panels))

  ggplot2::ggplot(x, ggplot2::aes(x = .data$neg_log10_p, y = .data$key)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$neg_log10_p, yend = .data$key),
                         colour = "#B5C8D3", linewidth = 0.5) +
    ggplot2::geom_point(colour = "#0072B2", size = 2.3) +
    ggplot2::facet_wrap(ggplot2::vars(.data$panel), ncol = 1, scales = "free_y") +
    ggplot2::scale_y_discrete(labels = labels) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
    ggplot2::labs(title = unique(x$rsid), y = NULL,
                  x = expression(-log[10](italic(P)))) +
    plotEvidenceTheme() +
    ggplot2::theme(axis.ticks.y = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(hjust = 0, size = 9),
                   panel.spacing.y = grid::unit(10, "pt"))
}
