#' Plot expression across developmental ages and brain regions
#'
#' @param x A human BrainSpan expression table from \code{genExpr()} or a
#'   developmental brain result from \code{genAsk()}. To reproduce a plot,
#'   pass the result's \code{main} table.
#' @param type Use \code{"expression"} for expression or \code{"coverage"}
#'   for BrainSpan donor counts by region and age.
#' @return An editable ggplot. Human results show median RNA expression
#'   and flag rows with one donor. Allen mouse timelines show median ISH
#'   signal across the available regional records in each age group.
#' @seealso \code{\link{genExpr}()}
#' @export
plotDev <- function(x, type = c("expression", "coverage")) {
  type <- match.arg(type)
  if (inherits(x, "gk_result")) x <- x$main
  if (!is.data.frame(x) || !all(c("gene", "stage", "expression") %in% names(x))) {
    stop("Supply a developmental brain expression result.", call. = FALSE)
  }
  days <- devStageDays(x$stage)
  if (type == "coverage") {
    if (!all(c("group", "donors") %in% names(x)) || !is.numeric(x$donors)) {
      stop("Supply a BrainSpan table with donor counts for the coverage plot.", call. = FALSE)
    }
    data <- x[is.finite(days) & !is.na(x$gene) & !is.na(x$group), , drop = FALSE]
    known <- is.finite(data$donors)
    if (!any(known) || anyDuplicated(data[c("gene", "stage", "group")]) ||
        any(data$donors[known] < 0 | data$donors[known] %% 1 != 0)) {
      stop("Supply one record per gene, region and age with valid donor counts.", call. = FALSE)
    }
    data$stage <- factor(data$stage, levels = unique(x$stage[order(days, na.last = NA)]))
    data$coverage <- factor(ifelse(known, ifelse(data$donors >= 3, "3+", data$donors), "Unknown"),
                            levels = c("0", "1", "2", "3+", "Unknown"))
    data$label <- ifelse(known, format(data$donors, trim = TRUE), "?")
    p <- ggplot2::ggplot(data, ggplot2::aes(.data$stage, .data$group, fill = .data$coverage)) +
      ggplot2::geom_tile(colour = "white", linewidth = 0.35) +
      ggplot2::geom_text(ggplot2::aes(label = .data$label), colour = "#172633", size = 2.8) +
      ggplot2::scale_fill_manual(values = c("0" = "#F4F5F6", "1" = "#F3D19B", "2" = "#C1DCE5",
                                         "3+" = "#83B3C4", "Unknown" = "#DADDE0"),
                                name = "Donors") +
      ggplot2::labs(title = "BrainSpan donor coverage", subtitle = toString(unique(data$gene)),
                    x = "Developmental age", y = NULL,
                    caption = "Blank cells have no input record. A question mark indicates an unavailable count.") +
      plotEvidenceTheme() +
      ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
    if (length(unique(data$gene)) > 1L) {
      p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$gene)) + ggplot2::labs(subtitle = NULL)
    }
    return(p)
  }
  data <- x[is.finite(x$expression) & is.finite(days), , drop = FALSE]
  if (!nrow(data)) stop("There are no measured stages to plot.", call. = FALSE)
  data$stage <- factor(data$stage, levels = unique(x$stage[order(days, na.last = NA)]))
  human <- all(c("group", "donors") %in% names(data))
  if (!human && (!all(grepl("^[EP]", data$stage)) || anyDuplicated(data[c("gene", "stage")]))) {
    stop("Supply a BrainSpan table or a summarized Allen mouse timeline.", call. = FALSE)
  }
  unit <- if (human) "Median RNA expression (RPKM)" else "Median ISH expression energy"
  source <- if (human) "BrainSpan RNA-seq | GENCODE v10" else "Allen Developing Mouse Brain Atlas"
  multiple_regions <- human && length(unique(data$group)) > 1L
  heatmap <- multiple_regions && nlevels(data$stage) > 1L
  if (heatmap) {
    p <- ggplot2::ggplot(data, ggplot2::aes(.data$stage, .data$group)) +
      ggplot2::geom_tile(ggplot2::aes(fill = .data$expression)) +
      ggplot2::geom_point(data = data[which(data$donors == 1L), ], shape = 1, size = 1.2, colour = "white") +
      ggplot2::scale_fill_viridis_c(name = unit, trans = "log1p") +
      ggplot2::labs(x = "Developmental age", y = NULL,
                    caption = paste(source, "Open circle indicates one donor. Colour uses a log1p scale.", sep = "\n"))
  } else {
    by_region <- multiple_regions
    p <- ggplot2::ggplot(data, ggplot2::aes(x = .data$stage, y = .data$expression))
    if (by_region) p <- p + ggplot2::aes(x = .data$group) + ggplot2::coord_flip()
    if (human) {
      data$donor_label <- ifelse(is.na(data$donors), "Donor count unavailable", paste("n =", data$donors))
      p <- p + ggplot2::geom_point(data = data, ggplot2::aes(shape = .data$donor_label), colour = "#236079", size = 2.8) +
        ggplot2::labs(shape = "Donors")
      interval <- if (all(c("q25", "q75") %in% names(data))) {
        data[which(data$donors > 1L & is.finite(data$q25) & is.finite(data$q75)), , drop = FALSE]
      }
      if (NROW(interval)) {
        p <- p + ggplot2::geom_errorbar(data = interval, ggplot2::aes(ymin = .data$q25, ymax = .data$q75),
                                       width = 0.11, linewidth = 0.45, colour = "#236079")
        source <- paste(source, "Bars show the interquartile range", sep = "\n")
      }
    } else {
      p <- p + ggplot2::geom_point(colour = "#236079", size = 2.8)
      source <- paste(source, "Each point summarizes available region records", sep = "\n")
    }
    p <- p + ggplot2::labs(x = if (!by_region) "Developmental age", y = unit, caption = source)
    if (by_region) p <- p + ggplot2::labs(subtitle = as.character(data$stage[1L]))
    if (human && !by_region) p <- p + ggplot2::labs(subtitle = unique(data$group))
  }
  genes <- unique(data$gene)
  if (length(genes) > 1L) p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$gene))
  plot <- p + ggplot2::labs(title = if (length(genes) == 1L) genes else "Developmental brain expression") +
    plotEvidenceTheme()
  if (heatmap) plot <- plot + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  plot
}
