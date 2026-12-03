#' Plot pan-cancer expression from Xena Toil
#'
#' @param id One or more human gene symbols or Ensembl gene IDs.
#' @param study TCGA cancer codes, such as `c("LUAD", "LUSC")`.
#'   Use `NULL` for all available cancer types.
#' @param group One or more of `"tumor"`, `"tcga_normal"` and `"gtex_normal"`.
#' @return A ggplot object. Its `data` contains the donor-level values.
#' @details All values use the published Toil `log2(TPM + 0.001)` scale.
#'   Multiple samples from the same donor within a group are summarized by
#'   their median. Dots and lines mark the median and interquartile range.
#'   Groups with fewer than ten donors are shown as individual points.
#'   Cancers that use the same GTEx tissue share the reference distribution.
#' @export
plotExpr <- function(id, study = NULL, group = c("tumor", "tcga_normal", "gtex_normal")) {
  ids <- exprIds(id)
  group <- unique(match.arg(group, several.ok = TRUE))
  if (!is.null(study) && (!is.character(study) || !length(study) ||
      anyNA(study) || any(!grepl("^[A-Za-z]{2,5}$", trimws(study))))) {
    stop("Supply TCGA cancer codes such as \"LUAD\".", call. = FALSE)
  }
  scope <- exprToilScope(if (is.null(study)) NULL else trimws(study))
  cancers <- scope$cancers
  samples <- scope$samples
  group_map <- c("Primary Tumor" = "tumor", "Solid Tissue Normal" = "tcga_normal",
                 "Normal Tissue" = "gtex_normal")
  samples$group <- unname(group_map[samples$sample_type])
  samples <- samples[samples$group %in% group, , drop = FALSE]
  if (!nrow(samples)) stop("No samples are available for the selected groups.", call. = FALSE)
  references <- data.frame(cancer = cancers, tissue = unname(exprToilTissues[cancers]))
  references <- references[!is.na(references$tissue), , drop = FALSE]
  observations <- dplyr::bind_rows(exprToilApply(ids, samples$sample_id,
    function(i, gene, expression) {
      data.frame(gene = gene, cancer = samples$cancer, tissue = samples$tissue,
                 donor = samples$donor, group = samples$group, expression = expression)
    }
  ))
  if (!nrow(observations)) stop("No matching genes were found in Toil.", call. = FALSE)
  gtex <- observations$group == "gtex_normal"
  normal <- merge(observations[gtex, setdiff(names(observations), "cancer")],
                  references, by = "tissue", sort = FALSE)
  observations <- dplyr::bind_rows(observations[!gtex, ], normal)
  donors <- observations[is.finite(observations$expression) & !is.na(observations$donor), ]
  if (!nrow(donors)) stop("No expression values are available for this selection.", call. = FALSE)
  donors <- dplyr::summarise(
    dplyr::group_by(unique(donors), .data$gene, .data$cancer, .data$group, .data$tissue, .data$donor),
    expression = stats::median(.data$expression), .groups = "drop"
  )
  genes <- unique(observations$gene)
  donors$gene <- factor(donors$gene, levels = genes)
  donors$group <- factor(donors$group, levels = group)
  spacing <- 0.88 / length(group)
  offsets <- (seq_along(group) - (length(group) + 1) / 2) * spacing
  donors$position <- length(cancers) + 1L - match(donors$cancer, cancers) - offsets[donors$group]
  donors <- dplyr::mutate(dplyr::group_by(donors, .data$gene, .data$cancer, .data$group),
                          n = dplyr::n(), density = .data$n >= 10L & dplyr::n_distinct(.data$expression) > 1L)
  donors <- dplyr::ungroup(donors)
  summary <- dplyr::summarise(
    dplyr::group_by(donors, .data$gene, .data$cancer, .data$group, .data$position),
    median = stats::median(.data$expression),
    q25 = stats::quantile(.data$expression, 0.25, names = FALSE),
    q75 = stats::quantile(.data$expression, 0.75, names = FALSE),
    .groups = "drop"
  )
  cols <- c(tumor = "#AC534A", tcga_normal = "#337A92", gtex_normal = "#AD8225")
  labels <- c(tumor = "TCGA tumor", tcga_normal = "TCGA adjacent normal", gtex_normal = "GTEx normal")
  shapes <- c(tumor = 16L, tcga_normal = 17L, gtex_normal = 18L)
  p <- ggplot2::ggplot(donors, ggplot2::aes(x = .data$expression, y = .data$position)) +
    ggplot2::geom_violin(data = donors[donors$density, ],
                         ggplot2::aes(fill = .data$group, group = interaction(.data$cancer, .data$group)),
                         orientation = "y", position = "identity", scale = "width",
                         width = spacing * 0.87, colour = "#42474B", linewidth = 0.22,
                         alpha = 0.66, show.legend = TRUE) +
    ggplot2::geom_point(data = donors[donors$n < 10L, ],
                        ggplot2::aes(colour = .data$group, shape = .data$group), size = 1.15, alpha = 0.72,
                        position = ggplot2::position_jitter(width = 0, height = spacing * 0.17, seed = 34)) +
    ggplot2::geom_linerange(data = summary, inherit.aes = FALSE,
                            ggplot2::aes(xmin = .data$q25, xmax = .data$q75, y = .data$position),
                            orientation = "y", linewidth = 0.42, colour = "#22272B") +
    ggplot2::geom_point(data = summary, inherit.aes = FALSE,
                        ggplot2::aes(x = .data$median, y = .data$position, shape = .data$group),
                        colour = "#22272B", size = 1.15) +
    ggplot2::scale_fill_manual(NULL, values = cols, limits = group, labels = labels[group], drop = FALSE) +
    ggplot2::scale_colour_manual(values = cols, guide = "none") +
    ggplot2::scale_shape_manual(values = shapes, guide = "none") +
    ggplot2::scale_y_continuous(breaks = rev(seq_along(cancers)), labels = cancers,
                                limits = c(0.5, length(cancers) + 0.5), expand = c(0, 0)) +
    ggplot2::labs(x = exprToilUnit, y = NULL, title = if (length(genes) == 1L) genes,
                  caption = paste("Median and IQR. Individual donors shown for n < 10.",
                                  "Blank positions indicate unavailable groups.",
                                  "UCSC Xena Toil RSEM.", sep = "\n")) +
    ggplot2::theme_minimal(base_size = 9, base_family = "sans") +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_line(colour = "#E6E8EA", linewidth = 0.22),
      panel.grid.major.x = ggplot2::element_line(colour = "#EDF0F1", linewidth = 0.22),
      axis.text = ggplot2::element_text(colour = "#272D31"),
      axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 6)),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0),
      plot.title = ggplot2::element_text(face = "bold", size = 12, margin = ggplot2::margin(b = 1)),
      plot.caption = ggplot2::element_text(hjust = 0, colour = "#434A50", size = 7,
                                           margin = ggplot2::margin(t = 9)),
      legend.position = "top", legend.justification = "left",
      legend.margin = ggplot2::margin(0, 0, 3, 0),
      legend.key.height = ggplot2::unit(3.5, "mm"),
      panel.spacing = ggplot2::unit(6, "mm"),
      plot.margin = ggplot2::margin(8, 12, 8, 8)
    )
  if (length(genes) > 1L) p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$gene), ncol = 2L)
  p
}
