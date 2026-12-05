#' Plot genomic coordinates and regulatory evidence
#'
#' @param x A table returned by \code{genRegion()}.
#' @param query Input label to use when \code{x} has multiple regions.
#' @return A ggplot object with genes, promoters and available regulatory
#'   tracks. Contact arcs connect the midpoints of the reported PLAC-seq
#'   bins. Arc heights separate contacts visually.
#' @seealso \code{\link{genRegion}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#plotregion}{Online function guide}
#' @examples
#' \donttest{
#' x <- genRegion("chr10:112945000-113031000", flank = 0, cell = "OPC")
#' plotRegion(x)
#' }
#' @export
plotRegion <- function(x, query = NULL) {
  windows <- attr(x, "regions")
  provenance <- attr(x, "provenance")
  if (!is.data.frame(x) || !nrow(x) || !is.data.frame(windows) || !"query" %in% names(x)) {
    stop("Supply a table returned by genRegion().", call. = FALSE)
  }
  if (is.null(query) && length(unique(x$query)) == 1L) query <- unique(x$query)
  if (!is.character(query) || length(query) != 1L || is.na(query) || !query %in% x$query) {
    stop("Choose one label from the 'query' column.", call. = FALSE)
  }
  win <- windows[match(query, windows$query), , drop = FALSE]
  data <- x[x$query == query, , drop = FALSE]
  palette <- c(Query = "#333D50", Gene = "#263748", Promoter = "#A9502D", cCRE = "#8B7D55",
               `OPC ATAC` = "#39857C", `OPC cCRE` = "#566DA0", `OPC contact` = "#655489")
  labels <- c(Query = "Input", Gene = "RefSeq genes", Promoter = "Promoters", cCRE = "ENCODE cCREs",
              `OPC ATAC` = "OPC ATAC peaks", `OPC cCRE` = "OPC cCREs", `OPC contact` = "OPC PLAC-seq")
  tracks <- names(palette)[names(palette) %in% data$type]
  data$lane <- match(data$type, tracks)
  intervals <- data[data$type != "OPC contact", , drop = FALSE]
  intervals$left <- pmax(intervals$start - 0.5, win$left - 0.5) / 1e6
  intervals$right <- pmin(intervals$end + 0.5, win$right + 0.5) / 1e6
  intervals$lane[intervals$type == "Gene" & intervals$strand == "-"] <-
    intervals$lane[intervals$type == "Gene" & intervals$strand == "-"] - 0.30
  gene <- intervals[intervals$type == "Gene", , drop = FALSE]
  contacts <- data[data$type == "OPC contact", , drop = FALSE]
  element_mid <- (contacts$start + contacts$end) / 2
  tss_mid <- (contacts$target_start + contacts$target_end) / 2
  anchors <- unique(data.frame(left = pmin(element_mid, tss_mid), right = pmax(element_mid, tss_mid),
                               lane = contacts$lane))
  spans <- anchors$right - anchors$left
  spread <- rank(spans, ties.method = "first") / max(1, nrow(anchors))
  arcs <- dplyr::bind_rows(lapply(seq_len(nrow(anchors)), function(i) {
    a <- anchors$left[i]
    b <- anchors$right[i]
    t <- seq(0, 1, length.out = 40L)
    height <- 0.16 + 0.25 * sqrt(spans[i] / max(1, win$right - win$left)) + 0.28 * spread[i]
    data.frame(x = (a + (b - a) * t) / 1e6, y = anchors$lane[i] + height * sin(pi * t), contact = i)
  }))
  p <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = seq_along(tracks), colour = "#E4EBEF", linewidth = 0.30) +
    ggplot2::geom_rect(data = intervals,
      ggplot2::aes(xmin = .data$left, xmax = .data$right, ymin = .data$lane - 0.09,
                   ymax = .data$lane + 0.09, fill = .data$type), show.legend = FALSE) +
    ggplot2::geom_text(data = gene, ggplot2::aes(x = (.data$left + .data$right) / 2,
      y = .data$lane + ifelse(.data$strand == "-", -0.32, 0.32),
      label = paste0(.data$gene, " (", .data$strand, ")")),
      colour = "#263748", size = 3, check_overlap = TRUE) +
    ggplot2::scale_fill_manual(values = palette) +
    ggplot2::scale_y_continuous(breaks = seq_along(tracks), labels = unname(labels[tracks]),
                               limits = c(0.6, length(tracks) + 0.8), expand = ggplot2::expansion(mult = 0)) +
    ggplot2::coord_cartesian(xlim = c(win$left - 0.5, win$right + 0.5) / 1e6) +
    ggplot2::labs(title = query, subtitle = paste(c(provenance$assembly,
                    if (!is.null(provenance$cell)) "Human midgestational neocortex"), collapse = " | "),
                  x = paste0(win$chr, " position (Mb)"), y = NULL) +
    plotEvidenceTheme() + ggplot2::theme(axis.ticks.y = ggplot2::element_blank(),
                                        axis.line.y = ggplot2::element_blank())
  if (nrow(arcs)) {
    endpoints <- unique(data.frame(x = c(anchors$left, anchors$right) / 1e6, y = anchors$lane))
    p <- p + ggplot2::geom_path(data = arcs, ggplot2::aes(.data$x, .data$y, group = .data$contact),
                               colour = palette[["OPC contact"]], alpha = 0.72, linewidth = 0.55) +
      ggplot2::geom_point(data = endpoints, ggplot2::aes(.data$x, .data$y),
                         colour = palette[["OPC contact"]], size = 1.35)
  }
  p
}
