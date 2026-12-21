#' Plot differential expression as a volcano plot
#'
#' Show effect size and statistical evidence together and label genes of interest.
#' @param deg_df DEG dataframe with gene id, logFC and stat(e.g. pvalue/qvalue).
#' @param stat_metric Statistic metric from "pvalue" or "p.adjust".
#' @param stat_cutoff Statistic cutoff, default is 0.05.
#' @param logFC_cutoff Log2 fold change cutoff, default is 1 which is actually 2 fold change.
#' @param up_color Point color for genes passing the positive cutoffs.
#' @param down_color Point color for genes passing the negative cutoffs.
#' @param other_color Color of other genes, default is "black".
#' @param show_gene Select genes to show, default is no genes to show.
#' @param dot_size Volcano dot size, default is 1.75.
#' @param alpha Volcano alpha degree, default is 0.4
#' @param layout Use "panel" with enrich to align bars with the effect
#'   thresholds. Red points pass both thresholds, blue points pass only the
#'   P threshold, grey points do not pass the P threshold. ORA bars use
#'   adjusted P on a common scale. Export near 105 by 143 mm with four
#'   short terms on each side. Use short labels for selected genes.
#' @param enrich Optional gene-set collection for \code{genORA}, a grouped
#'   ORA table with Cluster values up and down, or a named list of up and
#'   down tables containing Description and p.adjust. Supply one contrast
#'   with unique gene IDs, logFC and padj (or pvalue). When using a collection
#'   the complete tested genes form the supplied universe. The usual genORA
#'   annotation and set-size filters apply. ORA bars use adjusted P below
#'   stat_cutoff even when the points use raw P.
#' @param top Maximum number of terms per direction, ordered by adjusted P.
#' @param title Optional title for the composite.
#' @param x_limit Optional positive half-width of the composite volcano view.
#'   Genes outside the view still count towards totals and enrichment.
#' @param ... For a standalone volcano plot, other arguments from \code{plotTheme} function
#'
#' @importFrom dplyr mutate filter
#' @importFrom ggplot2 ggplot geom_point scale_color_manual geom_hline geom_vline labs  xlim guides
#'   guide_legend aes unit
#' @return A ggplot object. Each point is a gene. The x-axis is log2 fold change and the
#'   y-axis is minus log10 of the chosen P value. Colors mark genes that pass both
#'   cutoffs. With enrich, an editable patchwork or panel ggplot. Use
#'   \code{attr(p, "plot_data")} to recover points, displayed terms and ORA
#'   tables. Provide the same contrast and thresholds for precomputed results.
#'   The plot checks membership where original input IDs are available.
#'   Stored zero probabilities are plotted at the smallest positive normalized
#'   double value before taking the negative log.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#plotvolcano}{Online function guide}
#' @export
#' @examples
#' data("deg", package = "genekitr")
#' plotVolcano(deg, stat_metric = "p.adjust")
#' \dontrun{
#' p <- plotVolcano(de, enrich = pathways, show_gene = "Pdk4")
#' plotVolcano(de, enrich = pathways, layout = "panel")
#' ggplot2::ggsave("direction.pdf", p, width = 183, height = 167, units = "mm")
#' }
plotVolcano <- function(deg_df,
                        stat_metric = c("p.adjust", "pvalue"),
                        stat_cutoff = 0.05,
                        logFC_cutoff = 1,
                        up_color = "#E31A1C",
                        down_color = "#1F78B4",
                        other_color = "black",
                        show_gene = NULL,
                        dot_size = 1.75,
                        alpha = 0.4,
                        ..., enrich = NULL, top = 4L, title = NULL, x_limit = NULL,
                        layout = c("default", "panel")) {
  layout <- match.arg(layout)
  if (layout == "panel" && is.null(enrich))
    stop("Supply enrich for the panel layout.", call. = FALSE)

  #--- args ---#
  lst <- list(...) # store outside arguments in list
  stat_metric <- match.arg(stat_metric)

  if (!is.null(enrich)) {
    colours <- c(down = if (missing(down_color)) "#256A9B" else down_color,
                 up = if (missing(up_color)) "#C83F34" else up_color,
                 other = if (missing(other_color)) "#ADB7BD" else other_color)
    if (layout == "panel") {
      if (missing(up_color)) colours["up"] <- "#DF151C"
      if (missing(down_color)) colours["down"] <- "#DF151C"
      if (missing(other_color)) colours["other"] <- "#909090"
    }
    return(volcanoTerms(deg_df, enrich, stat_metric, stat_cutoff, logFC_cutoff, colours,
      top, show_gene, if (missing(dot_size)) .75 else dot_size, alpha, title, x_limit, layout))
  }

  #--- codes ---#
  ## set labels
  stat_metric_label <- ifelse(stat_metric == "pvalue", "P-value", "adjusted P-value")

  ## check column name
  # check adj.P.Val
  check_adjp <- which(grepl("^adj|^p[._ ]?adjust|qval|fdr", tolower(colnames(deg_df))))
  if (length(check_adjp) > 1) check_adjp <- check_adjp[1]

  # check pvalue
  check_p <- which(grepl("^p.*val.*", tolower(colnames(deg_df))))
  if (length(check_adjp) + length(check_p) == 0) {
    stop('Seems input data missing statistical column e.g. "pvalue"...')
  }

  # check logfc
  check_logfc <- which(grepl("^log.*|fold", tolower(colnames(deg_df))))
  if (length(check_logfc) == 0) {
    stop("Seems input data missing fold change column ...")
  }

  # check gene
  check_gene <- which(grepl("gene|entrezid|symbol|ensembl", tolower(colnames(deg_df))))
  if (length(check_gene) > 1 & !is.null(show_gene)) {
    for(i in check_gene){
      if(any(show_gene%in%deg_df[,i])) check_gene <- seq(ncol(deg_df))[i]
    }
  }else{
    check_gene = check_gene[1]
  }

  ## subset
  if (stat_metric == "pvalue") {
    plot_df <- deg_df[, c(check_gene, check_logfc, check_p)]
  } else {
    plot_df <- deg_df[, c(check_gene, check_logfc, check_adjp)]
  }

  plot_df <- plot_df %>% stats::setNames(c("gene", "logFC", "stat")) %>% # set pvalue/adjP as stat
    dplyr::mutate(change = as.factor(ifelse(stat < stat_cutoff & abs(logFC) > logFC_cutoff,
      ifelse(logFC > logFC_cutoff, "UP", "DOWN"), "NOT"
    )))

  #--- plot ---#
  xlim_range <- ceiling(max(max(plot_df$logFC), abs(min(plot_df$logFC))))
  p <- ggplot(data = plot_df, aes(x = logFC, y = -log10(stat), color = change)) +
    geom_point(alpha = alpha, size = dot_size) +
    scale_color_manual(values = c(down_color, other_color, up_color)) +
    geom_hline(yintercept = -log10(stat_cutoff), lty = 4, lwd = 0.6, alpha = 1) +
    geom_vline(xintercept = c(logFC_cutoff, -logFC_cutoff), lty = 4, lwd = 0.6, alpha = 1) +
    labs(x = "Log2 (fold change)", y = paste0("-Log10 (", stat_metric_label, ")")) +
    xlim(-xlim_range, xlim_range) +
    plotTheme(...)

  # show genes
  if (!"main_text_size" %in% names(lst)) lst$main_text_size <- 5
  if (!is.null(show_gene)) {
    show_gene_df <- plot_df %>%
      dplyr::filter(gene %in% show_gene) %>%
      dplyr::mutate(label = gene)
    p <- p + geom_point(
      data = show_gene_df, alpha = 1, size = dot_size, shape = 1,
      stroke = 1,
      color = "black"
    ) +
      ggrepel::geom_label_repel(
        data = show_gene_df, aes(label = label),
        show.legend = FALSE,
        size = lst$main_text_size / 3,
        box.padding = unit(0.35, "lines"),
        point.padding = unit(0.3, "lines")
      ) +
      guides(color = guide_legend(title = NULL))
  }

  suppressWarnings(print(p))
}
