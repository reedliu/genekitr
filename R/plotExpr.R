#' Plot tumor and normal expression distributions
#'
#' Visualize expression for selected human genes and cancer types in UCSC Xena.
#' @param id One or more human gene symbols or Ensembl gene IDs.
#' @param study TCGA cancer codes, such as \code{c("LUAD", "LUSC")}.
#'   Use \code{NULL} for all available cancer types.
#' @param group One or more of \code{"tumor"}, \code{"tcga_normal"} and \code{"gtex_normal"}.
#'   Defaults to all groups available for the selected atlas.
#' @param atlas Use \code{"toil"} for TCGA and GTEx, or \code{"tcga"} for TCGA Pan-Cancer Atlas.
#' @return A ggplot object. Dots and lines mark each group's median and interquartile
#'   range. \code{p$data} contains the donor-level expression values when the returned
#'   plot is assigned to \code{p}.
#' @details Toil uses \code{log2(TPM + 0.001)}. Pan-Cancer Atlas uses
#'   \code{log2(norm_value + 1)}.
#'   Multiple samples from the same donor within a group are summarized by
#'   their median.
#'   The violin density uses observations between the 2.5th and 97.5th
#'   percentiles. The median and interquartile range use all donor values.
#'   Groups with fewer than ten donors are shown as individual points.
#'   Cancers that use the same GTEx tissue share the reference distribution.
#' @seealso \code{\link{genExpr}()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#plotexpr}{Online function guide}
#' @export
#' @examples
#' \donttest{
#' p <- plotExpr("TFAP2A", study = c("LUAD", "LUSC"))
#' head(p$data)
#' }
plotExpr <- function(id, study = NULL, group = c("tumor", "tcga_normal", "gtex_normal"),
                     atlas = "toil") {
  ids <- exprIds(id)
  atlas <- match.arg(atlas, c("toil", "tcga"))
  toil <- atlas == "toil"
  groups <- if (toil) c("tumor", "tcga_normal", "gtex_normal") else c("tumor", "tcga_normal")
  if (missing(group)) group <- groups
  if (!toil && "gtex_normal" %in% group) {
    stop("Use atlas = \"toil\" to plot GTEx normal tissue.", call. = FALSE)
  }
  group <- unique(match.arg(group, groups, several.ok = TRUE))
  if (!is.null(study) && (!is.character(study) || !length(study) ||
      anyNA(study) || any(!grepl("^[A-Za-z]{2,5}$", trimws(study))))) {
    stop("Supply TCGA cancer codes such as \"LUAD\".", call. = FALSE)
  }
  study <- if (is.null(study)) NULL else trimws(study)
  scope <- if (toil) exprToilScope(study) else exprXenaScope(study)
  apply_expression <- if (toil) exprToilApply else exprXenaApply
  unit <- if (toil) exprToilUnit else exprXenaUnit
  source <- if (toil) "UCSC Xena Toil RSEM" else "UCSC Xena TCGA Pan-Cancer Atlas"
  cancers <- scope$cancers
  samples <- scope$samples
  if (!toil) samples$tissue <- rep(NA_character_, nrow(samples))
  group_map <- c("Primary Tumor" = "tumor", "Solid Tissue Normal" = "tcga_normal",
                 "Normal Tissue" = "gtex_normal")
  samples$group <- unname(group_map[samples$sample_type])
  samples <- samples[samples$group %in% group, , drop = FALSE]
  if (!nrow(samples)) stop("No samples are available for the selected groups.", call. = FALSE)
  observations <- dplyr::bind_rows(apply_expression(ids, samples$sample_id,
    function(i, gene, expression) {
      data.frame(gene = gene, cancer = samples$cancer, tissue = samples$tissue,
                 donor = samples$donor, group = samples$group, expression = expression)
    }
  ))
  if (!nrow(observations)) stop("No matching genes were found in ", source, ".", call. = FALSE)
  if ("gtex_normal" %in% group) {
    references <- data.frame(cancer = cancers, tissue = unname(exprToilTissues[cancers]))
    references <- references[!is.na(references$tissue), , drop = FALSE]
    gtex <- observations$group == "gtex_normal"
    normal <- merge(observations[gtex, setdiff(names(observations), "cancer")],
                    references, by = "tissue", sort = FALSE)
    observations <- dplyr::bind_rows(observations[!gtex, ], normal)
  }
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
                          n = dplyr::n(), density = .data$n >= 10L & dplyr::n_distinct(.data$expression) > 1L,
                          lo = stats::quantile(.data$expression, 0.025, names = FALSE),
                          hi = stats::quantile(.data$expression, 0.975, names = FALSE))
  donors <- dplyr::ungroup(donors)
  # Violin tails are trimmed to the 2.5-97.5th percentile so that a few near-zero donors
  # (floor of the log2 scale) do not stretch the shapes; summaries use all donors.
  violin <- donors[donors$density & donors$expression >= donors$lo & donors$expression <= donors$hi, ]
  summary <- dplyr::summarise(
    dplyr::group_by(donors, .data$gene, .data$cancer, .data$group, .data$position),
    median = stats::median(.data$expression),
    q25 = stats::quantile(.data$expression, 0.25, names = FALSE),
    q75 = stats::quantile(.data$expression, 0.75, names = FALSE),
    .groups = "drop"
  )
  cols <- c(tumor = "#C0504D", tcga_normal = "#3E8FB0", gtex_normal = "#E0A63A")
  labels <- c(tumor = "TCGA tumor", tcga_normal = "TCGA adjacent normal", gtex_normal = "GTEx normal")
  ink <- "#1F2429"
  dark <- vapply(cols, function(x) {
    m <- grDevices::col2rgb(x)[, 1] * 0.7
    grDevices::rgb(m[1], m[2], m[3], maxColorValue = 255)
  }, character(1))
  bands <- data.frame(ymin = rev(seq_along(cancers))[seq_along(cancers) %% 2L == 1L] - 0.5)
  bands$ymax <- bands$ymin + 1
  p <- ggplot2::ggplot(donors, ggplot2::aes(x = .data$expression, y = .data$position)) +
    ggplot2::geom_rect(data = bands, inherit.aes = FALSE,
                       ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = .data$ymin, ymax = .data$ymax),
                       fill = "#F4F5F6") +
    ggplot2::geom_violin(data = violin,
                         ggplot2::aes(fill = .data$group, colour = .data$group,
                                      group = interaction(.data$cancer, .data$group)),
                         orientation = "y", position = "identity", scale = "width", trim = TRUE,
                         width = spacing * 0.92, linewidth = 0.35, alpha = 0.85, show.legend = TRUE) +
    ggplot2::geom_point(data = donors[donors$n < 10L, ],
                        ggplot2::aes(colour = .data$group), shape = 16, size = 1.3, alpha = 0.8,
                        position = ggplot2::position_jitter(width = 0, height = spacing * 0.17, seed = 34)) +
    ggplot2::geom_linerange(data = summary, inherit.aes = FALSE,
                            ggplot2::aes(xmin = .data$q25, xmax = .data$q75, y = .data$position),
                            orientation = "y", linewidth = 1.1, lineend = "round", colour = ink) +
    ggplot2::geom_point(data = summary, inherit.aes = FALSE,
                        ggplot2::aes(x = .data$median, y = .data$position),
                        shape = 21, fill = "white", colour = ink, stroke = 0.5, size = 1.9) +
    ggplot2::scale_fill_manual(NULL, values = cols, limits = group, labels = labels[group], drop = FALSE) +
    ggplot2::scale_colour_manual(values = dark, guide = "none") +
    ggplot2::scale_y_continuous(breaks = rev(seq_along(cancers)), labels = cancers,
                                limits = c(0.5, length(cancers) + 0.5), expand = c(0, 0)) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.04)) +
    ggplot2::guides(fill = ggplot2::guide_legend(override.aes = list(alpha = 0.9, colour = NA))) +
    ggplot2::labs(x = unit, y = NULL, title = if (length(genes) == 1L) genes,
                  caption = paste("Dot, median; bar, interquartile range. Individual donors shown for n < 10.",
                                  "Violin tails trimmed to the 2.5th-97.5th percentile. Blank positions indicate unavailable groups.",
                                  paste0("Source: ", source, "."), sep = "\n")) +
    ggplot2::theme_classic(base_size = 10, base_family = "sans") +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_line(colour = "#DADDE0", linewidth = 0.25, linetype = "dashed"),
      axis.line = ggplot2::element_line(colour = ink, linewidth = 0.4),
      axis.ticks = ggplot2::element_line(colour = ink, linewidth = 0.4),
      axis.ticks.y = ggplot2::element_blank(),
      axis.text = ggplot2::element_text(colour = ink),
      axis.text.y = ggplot2::element_text(face = "bold", size = 9),
      axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 6)),
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0, size = 11),
      plot.title = ggplot2::element_text(face = "bold", size = 13, margin = ggplot2::margin(b = 2)),
      plot.title.position = "plot", plot.caption.position = "plot",
      plot.caption = ggplot2::element_text(hjust = 0, colour = "#555C62", size = 7,
                                           lineheight = 1.15, margin = ggplot2::margin(t = 10)),
      legend.position = "top", legend.justification = "left",
      legend.margin = ggplot2::margin(0, 0, 4, 0),
      legend.key.size = ggplot2::unit(3.5, "mm"),
      legend.text = ggplot2::element_text(size = 9),
      panel.spacing = ggplot2::unit(7, "mm"),
      plot.margin = ggplot2::margin(8, 12, 8, 8)
    )
  if (length(genes) > 1L) p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$gene), ncol = 2L)
  p
}
