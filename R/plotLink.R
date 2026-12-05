#' Plot candidate target genes and distance to their TSS
#'
#' @param x A data frame returned by \code{genLink()}.
#' @param element Element names or coordinates to show. The default displays
#'   all elements when eight or fewer are present.
#' @return An editable ggplot object. Each row represents a candidate gene.
#'   Point shapes show the contact record status. A ring marks the nearest
#'   TSS in the query window.
#' @seealso \code{\link{genLink}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#plotlink}{Online function guide}
#' @examples
#' \donttest{
#' x <- genLink("chr10:113028181-113028687", cell = "OPC")
#' plotLink(x)
#' }
#' @export
plotLink <- function(x, element = NULL) {
  required <- c("query", "element", "gene", "distance_bp", "contact", "nearest", "priority")
  if (!is.data.frame(x) || !all(required %in% names(x)) || !nrow(x)) {
    stop("Supply a nonempty table returned by genLink().", call. = FALSE)
  }
  if (!is.null(element)) {
    if (!is.character(element) || !length(element) || any(!element %in% x$element)) {
      stop("Choose element names from unique(x$element).", call. = FALSE)
    }
    x <- x[x$element %in% element, , drop = FALSE]
  } else if (nrow(unique(x[c("query", "element")])) > 8L) {
    stop("Use 'element' to choose the elements to plot from unique(x$element).", call. = FALSE)
  }
  x$panel <- if (length(unique(x$query)) == 1L) x$element else
    paste(x$element, x$query, sep = "\n")
  x$panel <- factor(x$panel, levels = unique(x$panel))
  levels <- c("Recorded", "No record", "Unavailable")
  x$contact <- factor(x$contact, levels = levels)
  # Use within-panel identifiers so candidate order can differ across elements.
  x$candidate <- paste(x$panel, x$gene, sep = "\r")
  order <- order(x$priority, x$distance_bp, x$gene, decreasing = TRUE)
  x$candidate <- factor(x$candidate, levels = unique(x$candidate[order]))
  labels <- c(Recorded = "Recorded", `No record` = "No record in track",
              Unavailable = "Track unavailable")
  ggplot2::ggplot(x, ggplot2::aes(x = .data$distance_bp / 1000, y = .data$candidate)) +
    ggplot2::geom_point(data = x[x$nearest, , drop = FALSE], shape = 1, size = 5.6,
                        stroke = 0.55, colour = "#242C34") +
    ggplot2::geom_point(ggplot2::aes(shape = .data$contact, colour = .data$contact),
                        size = 2.6, stroke = 0.9) +
    ggplot2::facet_grid(ggplot2::vars(.data$panel), scales = "free_y", space = "free_y") +
    ggplot2::scale_y_discrete(labels = function(value) sub("^.*\r", "", value)) +
    ggplot2::scale_shape_manual(values = c(Recorded = 16, `No record` = 4, Unavailable = 18),
                                labels = labels) +
    ggplot2::scale_colour_manual(values = c(Recorded = "#00736D", `No record` = "#657180",
                                           Unavailable = "#AD541B"), labels = labels) +
    ggplot2::labs(x = "Distance to closest TSS (kb)", y = NULL, shape = "Contact",
                  colour = "Contact", caption = "Ring marks the nearest TSS in the search window.") +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major.y = ggplot2::element_blank(),
                   panel.spacing.y = grid::unit(0.7, "lines"),
                   strip.text.y = ggplot2::element_text(angle = 0, hjust = 0),
                   strip.background = ggplot2::element_rect(fill = "#EFF3F5", colour = NA),
                   legend.position = "top", legend.justification = "left",
                   plot.caption = ggplot2::element_text(hjust = 0, margin = ggplot2::margin(t = 7)))
}
