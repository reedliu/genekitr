#' Plot genomic coordinates and regulatory evidence
#'
#' @param x A table returned by \code{genRegion()}.
#' @param query Input label to use when \code{x} has multiple regions.
#' @return A ggplot object with genes, promoters and available regulatory
#'   tracks. Contact arcs connect the midpoints of the reported contact
#'   bins. Arc heights separate contacts visually. Mouse forebrain ATAC
#'   peaks appear on one track per requested developmental stage.
#'   The OPC methylation tracks show low-methylated intervals and, when
#'   requested, CpG points on a 0 to 100 percent scale.
#'   A track marked (0) has no returned features in the selected window.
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
    choices <- unique(x$query)
    more <- if (length(choices) > 5L) " (see unique(x$query) for all labels)" else ""
    stop("Choose one 'query' label from ", paste(utils::head(choices, 5L), collapse = ", "),
         more, ".", call. = FALSE)
  }
  win <- windows[match(query, windows$query), , drop = FALSE]
  data <- x[x$query == query, , drop = FALSE]
  stages <- rev(provenance$forebrain$stage)
  palette <- c(Query = "#333D50", Gene = "#263748", Promoter = "#A9502D", cCRE = "#8B7D55",
               `OPC ATAC` = "#39857C", `OPC cCRE` = "#566DA0", `OPC LMR` = "#72944E",
               `OPC CpG` = "#297452", `OPC contact` = "#655489", Contact = "#655489",
               stats::setNames(rep("#39857C", length(stages)), stages))
  ccre_label <- if (identical(provenance$ccre, "ENCODE4 cCREregistry")) "ENCODE4 cCREs" else "ENCODE cCREs"
  labels <- c(Query = "Input", Gene = "RefSeq genes", Promoter = "Promoters", cCRE = ccre_label,
              `OPC ATAC` = "OPC ATAC peaks", `OPC cCRE` = "OPC cCREs",
              `OPC LMR` = "OPC low methylation", `OPC CpG` = "OPC CpG (0\u2013100%)",
              `OPC contact` = "OPC PLAC-seq", Contact = "Imported contacts")
  if (length(stages)) labels <- c(labels, stats::setNames(paste0(stages, " ATAC"), stages))
  data$track <- data$type
  is_atac <- data$type == "ATAC peak"
  if (any(is_atac)) data$track[is_atac] <- data$stage[is_atac]
  opc_tracks <- if (identical(provenance$cell, "OPC"))
    c("OPC ATAC", "OPC cCRE", "OPC contact", provenance$methylation)
  if (!is.null(provenance$contact_info)) opc_tracks <- c(opc_tracks, "Contact")
  empty_tracks <- setdiff(c(stages, opc_tracks), data$track)
  if (length(empty_tracks)) labels[empty_tracks] <- paste0(labels[empty_tracks], " (0)")
  tracks <- names(palette)[names(palette) %in% c(data$track, stages, opc_tracks)]
  data$lane <- match(data$track, tracks)
  in_bp <- win$right - win$left < 10000
  divisor <- if (in_bp) 1 else 1e6
  is_contact <- data$type %in% c("OPC contact", "Contact")
  intervals <- data[!is_contact & data$type != "OPC CpG", , drop = FALSE]
  intervals$left <- pmax(intervals$start - 0.5, win$left - 0.5) / divisor
  intervals$right <- pmin(intervals$end + 0.5, win$right + 0.5) / divisor
  intervals$lane[intervals$type == "Gene" & intervals$strand == "-"] <-
    intervals$lane[intervals$type == "Gene" & intervals$strand == "-"] - 0.30
  gene <- intervals[intervals$type == "Gene", , drop = FALSE]
  gene$label_x <- (gene$left + gene$right) / 2
  fraction <- (gene$label_x * divisor - win$left) / (win$right - win$left + 1)
  gene$label_just <- ifelse(fraction < 0.1, 0, ifelse(fraction > 0.9, 1, 0.5))
  contacts <- data[is_contact, , drop = FALSE]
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
    data.frame(x = (a + (b - a) * t) / divisor, y = anchors$lane[i] + height * sin(pi * t), contact = i)
  }))
  p <- ggplot2::ggplot() +
    ggplot2::geom_hline(yintercept = seq_along(tracks), colour = "#E4EBEF", linewidth = 0.30) +
    ggplot2::geom_rect(data = intervals,
      ggplot2::aes(xmin = .data$left, xmax = .data$right, ymin = .data$lane - 0.09,
                   ymax = .data$lane + 0.09, fill = .data$track), show.legend = FALSE) +
    ggplot2::geom_text(data = gene, ggplot2::aes(x = .data$label_x, hjust = .data$label_just,
      y = .data$lane + ifelse(.data$strand == "-", -0.32, 0.32),
      label = paste0(.data$gene, " (", .data$strand, ")")),
      colour = "#263748", size = 3, check_overlap = TRUE) +
    ggplot2::scale_fill_manual(values = palette) +
    ggplot2::scale_y_continuous(breaks = seq_along(tracks), labels = unname(labels[tracks]),
                               limits = c(0.6, length(tracks) + 0.8), expand = ggplot2::expansion(mult = 0)) +
    ggplot2::coord_cartesian(xlim = c(win$left - 0.5, win$right + 0.5) / divisor) +
    ggplot2::labs(title = query, subtitle = paste(c(provenance$assembly,
                    if (identical(provenance$cell, "OPC")) "Human midgestational neocortex",
                    provenance$contact_info$cell,
                    if (length(stages)) "ENCODE mouse bulk forebrain"), collapse = " | "),
                  x = paste0(win$chr, if (in_bp) " position (bp)" else " position (Mb)"), y = NULL) +
    plotEvidenceTheme() + ggplot2::theme(axis.ticks.y = ggplot2::element_blank(),
                                        axis.line.y = ggplot2::element_blank())
  if (in_bp) {
    breaks <- unique(round(pretty(c(win$left, win$right), n = 4)))
    breaks <- breaks[breaks >= win$left & breaks <= win$right]
    p <- p + ggplot2::scale_x_continuous(breaks = breaks,
      labels = function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE))
  }
  cpg_lane <- match("OPC CpG", tracks)
  if (!is.na(cpg_lane)) {
    cpg <- data[data$type == "OPC CpG", , drop = FALSE]
    p <- p + ggplot2::geom_hline(yintercept = cpg_lane + c(-0.32, 0.32), linewidth = 0.28,
                               colour = "#DEE7E6")
    if (nrow(cpg)) {
      p <- p + ggplot2::geom_point(data = cpg,
        ggplot2::aes(.data$start / divisor, .data$lane - 0.32 + 0.64 * .data$methylation),
        shape = 16, size = 0.85, alpha = 0.7, colour = palette[["OPC CpG"]])
    }
  }
  if (nrow(arcs)) {
    endpoints <- unique(data.frame(x = c(anchors$left, anchors$right) / divisor, y = anchors$lane))
    p <- p + ggplot2::geom_path(data = arcs, ggplot2::aes(.data$x, .data$y, group = .data$contact),
                               colour = palette[["OPC contact"]], alpha = 0.72, linewidth = 0.55) +
      ggplot2::geom_point(data = endpoints, ggplot2::aes(.data$x, .data$y),
                         colour = palette[["OPC contact"]], size = 1.35)
  }
  p
}
