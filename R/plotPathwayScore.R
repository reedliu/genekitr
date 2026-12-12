#' Plot pathway scores across samples
#'
#' @param x Result from \code{pathwayScore()}.
#' @param pathways Pathway IDs to show, in the desired order. Defaults to the
#'   first 20 scored pathways.
#' @param samples Sample IDs to show, in the desired order. Defaults to all
#'   samples.
#' @param pairs Optional data frame with unique \code{pair} IDs and two
#'   columns of sample IDs named \code{reference} and \code{comparison}.
#'   Each sample may appear in one pair. Leave \code{samples} unset.
#' @return A ggplot heatmap of scores on their original scale, or a heatmap
#'   of comparison minus reference within each supplied pair. Pathway labels
#'   include the number of measured and total members.
#' @seealso \code{pathwayScore()}
#' @export
plotPathwayScore <- function(x, pathways = NULL, samples = NULL, pairs = NULL) {
  if (!is.list(x) || !is.matrix(x$scores) || !is.data.frame(x$coverage) ||
      !length(x$scores)) {
    stop("Supply a result from pathwayScore().", call. = FALSE)
  }
  if (is.null(pathways)) pathways <- utils::head(rownames(x$scores), 20L)
  if (!length(pathways) || anyDuplicated(pathways) || !all(pathways %in% rownames(x$scores))) {
    stop("'pathways' must be unique IDs in rownames(x$scores).", call. = FALSE)
  }
  if (is.null(pairs)) {
    if (is.null(samples)) samples <- colnames(x$scores)
    if (!length(samples) || anyDuplicated(samples) || !all(samples %in% colnames(x$scores))) {
      stop("'samples' must be unique IDs in colnames(x$scores).", call. = FALSE)
    }
    scores <- x$scores[pathways, samples, drop = FALSE]
  } else {
    columns <- c("pair", "reference", "comparison")
    if (!is.null(samples) || !is.data.frame(pairs) || !nrow(pairs) ||
        !all(columns %in% names(pairs)) ||
        !all(vapply(pairs[columns], is.character, logical(1L))) ||
        anyNA(pairs[columns]) || any(!nzchar(trimws(pairs$pair))) || anyDuplicated(pairs$pair)) {
      stop("Supply a table of unique pair IDs, reference samples and comparison samples. Leave 'samples' unset.",
           call. = FALSE)
    }
    ids <- c(pairs$reference, pairs$comparison)
    if (anyDuplicated(ids) || !all(ids %in% colnames(x$scores))) {
      stop("Each reference or comparison sample must appear once and have a saved score.", call. = FALSE)
    }
    samples <- pairs$pair
    scores <- x$scores[pathways, pairs$comparison, drop = FALSE] -
      x$scores[pathways, pairs$reference, drop = FALSE]
  }
  coverage <- x$coverage[match(pathways, x$coverage$pathway), ]
  descriptions <- if (is.null(coverage$description)) pathways else coverage$description
  missing <- is.na(descriptions) | !nzchar(descriptions)
  descriptions[missing] <- pathways[missing]
  if (anyDuplicated(descriptions)) descriptions <- pathways
  labels <- paste0(descriptions, " (", coverage$matched, "/", coverage$members, ")")
  rows <- data.frame(sample = rep(samples, each = length(pathways)),
                     pathway = rep(labels, length(samples)), score = as.vector(scores))
  rows$sample <- factor(rows$sample, levels = samples)
  rows$pathway <- factor(rows$pathway, levels = rev(labels))
  method <- if (identical(x$metadata$method, "gsva")) "GSVA" else "ssGSEA"

  fill <- if (is.null(pairs)) {
    ggplot2::scale_fill_viridis_c(name = paste(method, "score"), option = "cividis")
  } else {
    limit <- max(abs(scores))
    if (limit == 0) limit <- 1
    ggplot2::scale_fill_gradient2(name = paste("Difference in", method, "score"),
      low = "#286B98", mid = "#F7F7F5", high = "#AA4E28", midpoint = 0, limits = c(-limit, limit))
  }
  p <- ggplot2::ggplot(rows, ggplot2::aes(.data$sample, .data$pathway, fill = .data$score)) +
    ggplot2::geom_tile(linewidth = 0.25, colour = "white") +
    fill + ggplot2::labs(x = if (is.null(pairs)) "Sample" else "Pair", y = NULL) +
    plotEvidenceTheme() +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  if (!is.null(pairs)) p <- p + ggplot2::labs(caption = "Within-pair difference = comparison score minus reference score.")
  p
}
