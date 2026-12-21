#' Plot published GWAS associations for a variant
#'
#' @param x A \code{genGwas()} table for one variant.
#' @return A ggplot object with one point per trait. The point marks the
#'   smallest P value among the supplied records. Counts beside trait names
#'   give the number of records in \code{x} for that trait.
#' @details P values are read in scientific notation on the log scale to
#'   retain values below R's numeric range.
#' @seealso \code{\link{genGwas}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#plotgwas}{Online function guide}
#' @examples
#' \donttest{
#' plotGwas(genGwas("rs174546", n = 8))
#' }
#' @export
plotGwas <- function(x) {
  if (!is.data.frame(x) || !all(c("rsid", "trait", "p", "status") %in% names(x)) ||
      length(unique(x$rsid)) != 1L) {
    stop("Supply a genGwas() table for one variant.", call. = FALSE)
  }
  x <- x[x$status %in% "reported" & !is.na(x$trait) & nzchar(x$trait), , drop = FALSE]
  if (!nrow(x)) stop("No reported GWAS traits are available to plot.", call. = FALSE)
  parts <- strsplit(tolower(as.character(x$p)), "e", fixed = TRUE)
  mantissa <- suppressWarnings(as.numeric(vapply(parts, "[", character(1L), 1L)))
  exponent <- suppressWarnings(as.numeric(vapply(parts, "[", character(1L), 2L)))
  exponent[lengths(parts) == 1L] <- 0
  if (any(!is.finite(mantissa) | mantissa <= 0 | !is.finite(exponent) | lengths(parts) > 2L)) {
    stop("The GWAS table contains an invalid P value.", call. = FALSE)
  }
  x$score <- -(log10(mantissa) + exponent)
  if (any(x$score < 0)) stop("The GWAS table contains a P value greater than 1.", call. = FALSE)
  x <- dplyr::summarise(x, score = max(.data$score), records = dplyr::n(), .by = c("rsid", "trait"))
  x <- x[order(x$score, x$trait), , drop = FALSE]
  label <- stringr::str_wrap(sprintf("%s (%d)", x$trait, x$records), width = 46)
  x$label <- factor(label, levels = unique(label))
  ggplot2::ggplot(x, ggplot2::aes(.data$score, .data$label)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = .data$score, yend = .data$label),
                         colour = "#AFC4D0", linewidth = 0.65) +
    ggplot2::geom_point(colour = "#1B6683", size = 2.7) +
    ggplot2::labs(title = unique(x$rsid), subtitle = "Published traits \u00b7 NHGRI-EBI GWAS Catalog",
                  x = "\u2212log10(minimum reported P)", y = NULL,
                  caption = "Counts indicate supplied Catalog records per trait.") +
    plotEvidenceTheme() + ggplot2::theme(axis.ticks.y = ggplot2::element_blank())
}
