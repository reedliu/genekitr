#' Plot ranked pathway enrichment
#'
#' Use a summary plot to compare pathways or a running-score plot to inspect one pathway
#' along the gene ranking.
#' @param gsea_list GSEA result from \code{genGSEA} function
#' @param plot_type GSEA plot type, one of 'volcano', 'classic', 'fgsea', 'ridge' or 'bar'.
#' @param stats_metric Statistic metric from one of "pvalue", "p.adjust", "qvalue".
#' @param show_pathway Select plotting pathways by number (will choose top N pathways)
#' or exact pathway IDs (choose from the ID column).
#' @param show_gene Optional genes to label in the classic plot. Use IDs from
#'   the saved ranking, or original input IDs when present. Defaults to no labels.
#' @param colour Colour vector. For heatmaps supply the low and high colours.
#' @param wrap_length Numeric, wrap text if longer than this length. Default is NULL.
#' @param label_by Select which column as the label. If user wants to modify labels in plot,
#' please modify the "Description" column and set the argument as "description". Default
#' is by 'id'.
#' @param layout Use "panel" with a heatmap for a compact ggplot. The box
#'   marks the rank span of displayed genes. The peak guide uses the running
#'   score. Matrix rows appear as columns and samples run from top to bottom
#'   in input order. Use short titles and labels. Export near 105 by 96 mm.
#' @param heatmap Optional numeric matrix of values to display, with unique
#'   gene IDs from the saved ranking in rows and named samples in columns.
#'   Supply one pathway ID or omit it to use the first result. By default
#'   this selects the classic curve. Values are displayed without scaling.
#' @param top Maximum number of matched leading-edge genes to display.
#'   Select from the enriched end, then display in increasing rank order.
#' @param labels Optional named character vector from ranked IDs to display names.
#' @param title,legend Title and colour key for the linked heatmap.
#' @param ... For plots without a heatmap, other arguments transfer to \code{plotTheme} function
#'
#' @importFrom ggplot2 ggplot aes geom_point xlab ylab scale_color_manual geom_hline expansion
#'   element_blank element_rect margin geom_linerange scale_y_continuous geom_segment geom_bar
#'   scale_fill_manual geom_hline element_line geom_line scale_colour_manual guide_colourbar
#' geom_bar
#'   scale_fill_manual geom_hline element_line geom_line scale_colour_manual
#' guide_colourbar
#' @importFrom dplyr filter arrange slice_head select rename group_by summarise case_when mutate
#'   pull all_of
#'
#' @return A plot object for display or export. A summary bar plot shows the normalized
#'   enrichment score (\code{NES}). A classic plot shows the running score and member
#'   positions in the ranking. The \code{fgsea} plot uses the saved statistics.
#'   The classic plot labels each selected pathway with its normalized enrichment
#'   score, adjusted P value and number of members found in the saved ranking.
#'   The volcano plot marks stored zero probabilities as triangles at a display
#'   ceiling and reports rows with unavailable coordinates in the caption.
#'   With a heatmap, an editable patchwork or panel ggplot. Inspect \code{attr(p, "plot_data")}
#'   for the pathway, curve, hits, leading edge, displayed genes and tile values.
#'   In the default layout green ticks mark leading-edge genes. Grey tiles are missing observations.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#plotgsea}{Online function guide}
#' @export
#' @examples
#' \dontrun{
#' # fit is returned by genGSEA().
#' plotGSEA(fit, plot_type = "bar", show_pathway = 5, label_by = "description")
#'
#' saveRDS(fit, "gsea.rds")
#' saved <- readRDS("gsea.rds")
#' pathway <- saved$gsea_df[[1]][1]
#' plotGSEA(saved, plot_type = "fgsea", show_pathway = pathway)
#' # paired contains within-donor log2 expression differences.
#' p <- plotGSEA(saved, show_pathway = pathway, heatmap = paired, legend = "Change")
#' plotGSEA(saved, heatmap = paired, layout = "panel")
#' ggplot2::ggsave("leading-edge.pdf", p, width = 183, height = 121, units = "mm")
#' }
plotGSEA <- function(gsea_list,
                     plot_type = c("volcano", "classic", "fgsea", "ridge", "bar"),
                     stats_metric = c("p.adjust", "pvalue", "qvalue"),
                     show_pathway = NULL,
                     show_gene = NULL,
                     colour = NULL,
                     wrap_length = NULL,
                     label_by = c('id','description'),
                     ..., heatmap = NULL, top = 24L, labels = NULL,
                     title = NULL, legend = "Value", layout = c("default", "panel")) {
  layout <- match.arg(layout)
  if (layout == "panel" && is.null(heatmap))
    stop("Supply a heatmap matrix for the panel layout.", call. = FALSE)

  #--- args ---#
  lst <- list(...) # store outside arguments in list
  stopifnot(is.list(gsea_list))
  if (!is.null(heatmap) && missing(plot_type)) plot_type <- "classic"
  plot_type <- match.arg(plot_type)
  stats_metric <- match.arg(stats_metric)
  label_by <- match.arg(label_by)
  gsea_df <- gsea_list$gsea_df
  if (!is.data.frame(gsea_df) || !nrow(gsea_df)) {
    stop("Supply a GSEA result with at least one reported pathway.", call. = FALSE)
  }
  if (!"ID" %in% names(gsea_df)) names(gsea_df)[1L] <- "ID"
  if (!is.null(heatmap)) {
    if (plot_type != "classic" || !is.null(show_gene))
      stop("Use 'heatmap' with a single classic pathway and omit 'show_gene'.", call. = FALSE)
    out <- gseaHeatmap(gsea_list, gsea_df, show_pathway, heatmap, top, labels, colour,
                       stats_metric, title, legend)
    if (layout == "panel") {
      data <- attr(out, "plot_data")
      if (is.null(title)) title <- if ("Description" %in% names(data$pathway))
        gsub("_", " ", as.character(data$pathway$Description)) else data$pathway$ID
      if (is.null(colour)) colour <- c("#2946E1","#EE1A22")
      out <- panelGsea(data, title, stats_metric, legend, colour)
      attr(out, "plot_data") <- data
    }
    return(out)
  }
  geneset <- gsea_list$geneset
  gl <- gsea_list$genelist

  if (is.null(gl) && plot_type %in% c("classic", "fgsea", "ridge")) {
    stop("Supply the original ranks and gene sets when importing fgsea to draw this plot.",
         call. = FALSE)
  }

  legends <- c("p.adjust", "pvalue", "qvalue")
  if (!stats_metric %in% colnames(gsea_list$gsea_df)) {
    stop(
      stats_metric, " not included in this dataframe, try: ",
      paste(intersect(colnames(gsea_list$gsea_df), legends), collapse = " | ")
    )
  }

  if (!is.null(show_pathway) && is.numeric(show_pathway) &&
      (!length(show_pathway) || any(!is.finite(show_pathway) |
                                     show_pathway < 1 | show_pathway != floor(show_pathway)))) {
    stop("Choose a positive whole number of pathways or supply pathway IDs.", call. = FALSE)
  }

  #--- codes ---#
  ## set labels
  stats_metric_label <- ifelse(stats_metric == "pvalue", "Pvalue",
    ifelse(stats_metric == "p.adjust", "P.adjust", "FDR")
  )

  #--- volcano plot ---#
  # x-axis: NES
  # y-axis: stats value
  if (plot_type == "volcano") {
    if (!"main_text_size" %in% names(lst)) lst$main_text_size <- 8
    if(is.null(show_pathway)) show_pathway = 3

    gsea_df <- gsea_df[order(gsea_df$NES, decreasing = TRUE), ]
    plot_df <- gsea_df
    probability <- plot_df[[stats_metric]]
    valid <- is.finite(plot_df$NES) & is.finite(probability) & probability >= 0 & probability <= 1
    if (!any(valid)) stop("No pathways have finite NES and valid probabilities to plot.", call. = FALSE)
    selected <- if (is.numeric(show_pathway) && length(show_pathway) == 1L) {
      c(utils::head(plot_df$ID[valid & plot_df$NES > 0], show_pathway),
        utils::head(rev(plot_df$ID[valid & plot_df$NES < 0]), show_pathway))
    } else gseaPlotPathways(show_pathway, plot_df$ID)
    plot_df$group <- ifelse(plot_df$ID %in% selected & plot_df$NES > 0, "Up",
                            ifelse(plot_df$ID %in% selected & plot_df$NES < 0, "Down", "ignore"))

    if (is.null(colour)) colour <- c("#B34F29", "#286B98", "#98A4AC")
    zero <- valid & probability == 0
    plot_df$display_score <- NA_real_
    plot_df$display_score[valid & !zero] <- -log10(probability[valid & !zero])
    if (any(zero)) {
      highest <- max(c(0, plot_df$display_score), na.rm = TRUE)
      plot_df$display_score[zero] <- highest + max(0.5, highest * 0.1)
    }
    plot_df$stored_zero <- zero
    labels <- if (label_by == "id") plot_df$ID else as.character(plot_df$Description)
    missing_label <- is.na(labels) | !nzchar(labels)
    labels[missing_label] <- plot_df$ID[missing_label]
    if (!is.null(wrap_length)) labels <- stringr::str_wrap(labels, width = wrap_length)
    plot_df$display_label <- ifelse(plot_df$group == "ignore", "", labels)
    caption <- c(
      if (any(zero)) "Triangles show stored zero probabilities at a display ceiling.",
      if (any(!valid)) sprintf(ngettext(sum(!valid), "%d row lacks a plottable score or probability.",
                                        "%d rows lack a plottable score or probability."), sum(!valid))
    )
    observed <- plot_df[valid, , drop = FALSE]
    p <- ggplot(plot_df, aes(x = NES, y = .data$display_score)) +
      geom_point(data = observed, aes(colour = group, shape = .data$stored_zero), size = 2.35) +
      scale_color_manual(breaks = c("Up", "Down"),
                         values = stats::setNames(colour, c("Up", "Down", "ignore")), name = "") +
      ggplot2::scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 17), guide = "none") +
      ggrepel::geom_text_repel(data = observed, aes(label = .data$display_label),
        size = max(2.4, lst$main_text_size / 3.3), seed = 1L, max.overlaps = Inf,
        box.padding = 0.45, point.padding = 0.4, min.segment.length = 0.3,
        segment.size = 0.25, segment.colour = "#8C989F", show.legend = FALSE) +
      labs(x = "Normalized enrichment score", y = paste0("-log10(", stats_metric_label, ")"),
           caption = if (length(caption)) paste(caption, collapse = "\n")) +
      scale_y_continuous(expand = expansion(mult = c(0.06, 0.16))) +
      plotTheme(...)
  }

  #--- classic plot ---#
  # GSEA rank list
  if (plot_type == "classic") {
    genelist <- stats::setNames(gl[[2L]], gl[[1L]])
    exponent <- as.numeric(gsea_list$exponent)
    input_ids <- gl$input_id
    if (is.null(show_pathway)) show_pathway <- 3L
    show_pathway <- gseaPlotPathways(show_pathway, gsea_df$ID)

    if (is.null(colour)) {
      colour <- c(
        "\\#5DA5DAFF", "\\#FAA43AFF", "\\#60BD68FF", "\\#F15854FF", "\\#B276B2FF",
        "\\#8D4B08FF", "\\#DECF3FFF", "\\#F17CB0FF", "\\#66E3D9FF", "\\#00FF7FFF",
        "\\#E31A1CFF", "\\#FFFF99FF"
      )
      colour <- stringr::str_remove_all(colour, ".*#") %>% paste0("#", .)
    }

    plot_df <- do.call(rbind, lapply(show_pathway, function(term) {
      calcScore(geneset, genelist, term, exponent)
    }))
    plot_df$input_id <- if (is.null(input_ids)) plot_df$gene else input_ids[plot_df$x]
    labels <- show_pathway
    if (label_by == "description") {
      labels <- as.character(gsea_df$Description[match(show_pathway, gsea_df$ID)])
      missing <- is.na(labels) | !nzchar(labels)
      labels[missing] <- show_pathway[missing]
      repeated <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
      labels[repeated] <- paste0(labels[repeated], " (", show_pathway[repeated], ")")
    }
    terms <- gsea_df[match(show_pathway, gsea_df$ID), , drop = FALSE]
    matched <- vapply(show_pathway, function(id) {
      sum(plot_df$position[plot_df$Description == id])
    }, integer(1L))
    stats_labels <- paste0("NES ", formatC(terms$NES, digits = 2, format = "f"),
                           " | adjusted P ", format.pval(terms$p.adjust, digits = 2),
                           " | ", matched, " ranked members")
    labels <- paste(labels, stats_labels, sep = "\n")
    rank_ticks <- pretty(c(1, length(genelist)))
    rank_ticks <- rank_ticks[rank_ticks >= 1 & rank_ticks <= length(genelist)]
    rank_axis <- ggplot2::scale_x_continuous(limits = c(0.5, length(genelist) + 0.5),
                                           breaks = rank_ticks, expand = expansion(mult = 0.02))
    description_color <- stats::setNames(rep(colour, length.out = length(show_pathway)), show_pathway)
    names(labels) <- show_pathway

    p1 <- ggplot(plot_df, aes(x = .data$x)) + rank_axis +
      xlab(NULL) +
      geom_line(aes(y = .data$runningScore, color = .data$Description), linewidth = 1) +
      scale_color_manual(values = description_color, labels = labels) +
      geom_hline(yintercept = 0, lty = "longdash", lwd = 0.2) +
      ylab("Enrichment\n Score") +
      plotTheme(remove_grid = T, ...) +
      theme(
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.line.x = element_blank(),
        legend.position = "top", legend.title = element_blank(),
        legend.background = element_rect(fill = "transparent"),
        plot.margin = margin(t = .2, r = .2, b = .2, l = .2, unit = "cm")
      )

    # size for three panels
    panel_size <- c(1.5, .5, 1.5)

    i <- 0
    for (term in unique(plot_df$Description)) {
      idx <- which(plot_df$ymin != 0 & plot_df$Description == term)
      plot_df[idx, "ymin"] <- i
      plot_df[idx, "ymax"] <- i + 1
      i <- i + 1
    }

    p2 <- ggplot(plot_df, aes(x = .data$x)) + rank_axis +
      geom_linerange(data = plot_df[plot_df$position == 1L, , drop = FALSE], aes(ymin = .data$ymin, ymax = .data$ymax, color = .data$Description)) +
      xlab(NULL) +
      ylab(NULL) +
      scale_color_manual(values = description_color) +
      plotTheme(remove_legend = T, remove_grid = T, remove_main_text = T, ...) +
      scale_y_continuous(expand = c(0, 0)) +
      theme(
        plot.margin = margin(t = .05, b = .05, unit = "cm"),
        axis.line.x = element_blank(),
        axis.ticks = element_blank()
      )


    plot_df$y <- plot_df$genelist

    select_genes <- plot_df[plot_df$position == 1L &
      (plot_df$gene %in% show_gene | plot_df$input_id %in% show_gene), , drop = FALSE]
    select_genes$gene <- ifelse(select_genes$input_id %in% show_gene,
                                select_genes$input_id, select_genes$gene)
    gene_color <- description_color[unique(select_genes$Description)]
    if (!"main_text_size" %in% names(lst)) lst$main_text_size <- 8

    p3 <- ggplot(plot_df) + rank_axis +
      geom_segment(aes(x = .data$x, xend = .data$x, y = .data$y, yend = 0),
        color = "grey"
      ) +
      geom_bar(
        data = select_genes,
        aes(x = x, y = y, fill = Description, color = Description),
        position = "dodge", stat = "identity", width = 0.5
      ) +
      scale_fill_manual(values = gene_color, guide = "none") +
      scale_color_manual(values = gene_color, guide = "none") +
      geom_hline(yintercept = 0, lty = 2, lwd = 0.2) +
      ylab("Ranked list\n metric") +
      xlab("Rank in ordered dataset") +
      plotTheme(remove_grid = T, ...) +
      # show gene names
      ggrepel::geom_text_repel(
        data = select_genes,
        aes(x = x, y = y, label = gene, color = Description),
        show.legend = FALSE,
        max.overlaps = Inf,
        direction = "x",
        angle = 90,
        size = lst$main_text_size / 3.5, box.padding = unit(0.35, "lines"),
        point.padding = unit(0.3, "lines")
      ) +
      theme(plot.margin = margin(t = .20, r = .2, b = .2, l = .2, unit = "cm"))

    pl <- list(p1, p2, p3)
    n <- length(pl)
    pl[[n]] <- pl[[n]] +
      theme(
        axis.line.x = element_line(),
        axis.ticks.x = element_line()
      )

    p <- cowplot::plot_grid(plotlist = pl, ncol = 1, align = "v", axis = "lr", rel_heights = panel_size)
  }

  #--- fgsea plot ---#
  if (plot_type == "fgsea") {
    if (is.null(show_pathway)) show_pathway <- 3L

    statistics <- attr(gsea_list, "gsea_statistics", exact = TRUE)
    if (is.null(statistics)) {
      # Older and imported results store their statistics in the pathway table.
      statistics <- data.frame(pathway = gsea_df$ID, ES = gsea_df$enrichmentScore,
                               NES = gsea_df$NES, pval = gsea_df$pvalue,
                               padj = gsea_df$p.adjust)
    }
    if (is.numeric(show_pathway) && length(show_pathway) == 1L) {
      by_p <- statistics[order(statistics$pval), , drop = FALSE]
      up <- utils::head(by_p$pathway[which(by_p$ES > 0)], show_pathway)
      down <- utils::head(by_p$pathway[which(by_p$ES < 0)], show_pathway)
      show_pathway <- c(up, down)
    } else show_pathway <- gseaPlotPathways(show_pathway, statistics$pathway)
    if (!length(show_pathway)) stop("Choose a pathway with stored GSEA statistics.", call. = FALSE)
    members <- geneset[[1L]] %in% show_pathway
    pathways <- split(as.character(geneset[[2L]][members]), geneset[[1L]][members])
    pathways <- lapply(pathways[show_pathway], unique)
    ranks <- stats::setNames(gl[[2L]], gl[[1L]])
    p <- fgsea::plotGseaTable(pathways, ranks, statistics,
                             gseaParam = as.numeric(gsea_list$exponent))
  }

  #--- ridge plot ---#
  if (plot_type == "ridge") {
    if (is.null(show_pathway)) show_pathway <- 3L
    selected <- gseaPlotPathways(show_pathway, gsea_df$ID)
    edges <- gsea_df[gsea_df$ID %in% selected, c("ID", stats_metric, "core_enriched_geneID")]
    edges <- tidyr::separate_rows(edges, core_enriched_geneID, sep = "/")
    plot_df <- merge(edges, gl, by.x = "core_enriched_geneID", by.y = "ID")
    if (!nrow(plot_df)) stop("No saved leading-edge scores for these pathways.", call. = FALSE)
    term_order <- names(sort(tapply(plot_df$logfc, plot_df$ID, sum)))
    plot_df$ID <- factor(plot_df$ID, levels = term_order)
    ridge_labels <- if (label_by == "description") {
      stats::setNames(as.character(gsea_df$Description), gsea_df$ID)
    } else ggplot2::waiver()

    if(is.null(colour)){
      colour = c("#E31A1C","#1F78B4")
    }
    up_color = colour[1]; down_color = colour[2]

    p <- ggplot(plot_df, aes(x = .data$logfc, y = .data$ID, fill = .data[[stats_metric]])) +
      ggridges::geom_density_ridges() +
      ggplot2::scale_y_discrete(labels = ridge_labels) +
      scale_fill_continuous(
        low = up_color, high = down_color, name = stats_metric,
        guide = guide_colorbar(reverse = TRUE)
      ) +
      ylab(NULL) +
      xlab("log2(Fold Change)") +
      guides(fill = guide_colourbar(title = stats_metric_label, reverse = T)) +
      plotTheme(remove_grid = T, ...)
  }

  #--- two-side barplot ---#
  ## bar with p.adjust>0.05 showed grey
  if (plot_type == "bar") {
    if (!is.null(show_pathway)) {
      selected <- gseaPlotPathways(show_pathway, gsea_df$ID)
      gsea_df <- gsea_df[match(selected, gsea_df$ID), , drop = FALSE]
    }

    if(label_by == 'id'){
      gsea_df <- gsea_df %>%
        dplyr::select(ID, NES, "p.adjust") %>%
        dplyr::mutate(
          padj.group = cut(.$p.adjust, breaks = c(-Inf, 0.05, Inf), labels = c(1, 0)),
          nes.group = cut(.$NES, breaks = c(-Inf, 0, Inf), labels = c(0, 1)),
          comb.group = paste0(padj.group, nes.group)
        ) %>%
        dplyr::mutate(group = dplyr::case_when(
          comb.group == "10" ~ "A", # A is nes<0 & p<0.05
          comb.group == "11" ~ "B", # B is nes>0 & p<0.05
          TRUE ~ "C"
        )) %>% # C is grey
        dplyr::arrange(NES) %>%
        dplyr::mutate(index = 1:dplyr::n())

    }else{
      gsea_df <- gsea_df %>%
        dplyr::select(Description, NES, "p.adjust") %>%
        dplyr::rename(ID = Description) %>%
        dplyr::mutate(
          padj.group = cut(.$p.adjust, breaks = c(-Inf, 0.05, Inf), labels = c(1, 0)),
          nes.group = cut(.$NES, breaks = c(-Inf, 0, Inf), labels = c(0, 1)),
          comb.group = paste0(padj.group, nes.group)
        ) %>%
        dplyr::mutate(group = dplyr::case_when(
          comb.group == "10" ~ "A", # A is nes<0 & p<0.05
          comb.group == "11" ~ "B", # B is nes>0 & p<0.05
          TRUE ~ "C"
        )) %>% # C is grey
        dplyr::arrange(NES) %>%
        dplyr::mutate(index = 1:dplyr::n())
    }


    if (!"main_text_size" %in% names(lst)) lst$main_text_size <- 8

    if (is.null(colour)) {
      colour <- c("\\#1F78B4", "\\#E31A1C", "\\#A9A9A9")
      colour <- stringr::str_remove_all(colour, ".*#") %>% paste0("#", .)
    }

    p <- ggplot(gsea_df, aes(x = index, y = NES, fill = group)) +
      geom_bar(stat = "identity", width = 0.8) +
      scale_fill_manual(values = c("A" = colour[1], "B" = colour[2], "C" = colour[3])) +
      scale_x_discrete(expand = expansion(add = .5)) +
      scale_y_continuous() +
      coord_flip()

    # use fixed hjust instead of "inward"/"outward": the latter depends on where zero sits
    # relative to the panel centre, so labels randomly ended up on top of the bars
    pos_new <- sum(gsea_df$NES>0); neg_nes <- sum(gsea_df$NES<0)
    if(neg_nes == 0 & pos_new != 0 ){
      # only positive bars: labels inside the bars, starting from zero
      p <- p +
        geom_text(
          data = subset(gsea_df, NES > 0),
          aes(x = index, y = 0, label = paste0("  ", ID), color = padj.group),
          size = lst$main_text_size / 3.6, hjust = 0
        )
    }else if(neg_nes != 0 & pos_new == 0 ){
      # only negative bars: labels inside the bars, ending at zero
      p <- p +
        geom_text(
          data = subset(gsea_df, NES < 0),
          aes(x = index, y = 0, label = paste0(ID, "  "), color = padj.group),
          size = lst$main_text_size / 3.6, hjust = 1
        )
    }else{
      # two-side: zero is placed at the centre and labels sit on the opposite side of the bars
      nes_lim <- max(abs(gsea_df$NES))
      p <- p +
        ggplot2::expand_limits(y = c(-nes_lim, nes_lim)) +
        geom_text(
          data = subset(gsea_df, NES > 0),
          aes(x = index, y = 0, label = paste0(ID, "  "), color = padj.group),
          size = lst$main_text_size / 3.6, hjust = 1
        ) +
        geom_text(
          data = subset(gsea_df, NES < 0),
          aes(x = index, y = 0, label = paste0("  ", ID), color = padj.group),
          size = lst$main_text_size / 3.6, hjust = 0
        )
    }

    p <- p +
      scale_colour_manual(values = c("black", colour[3])) +
      labs(x = "", y = "Normalized enrichment score") +
      plotTheme(remove_grid = T, remove_legend = T, ...)
  }

  suppressMessages(print(p))
}


gseaPlotPathways <- function(selection, ids) {
  if (is.numeric(selection)) {
    if (length(selection) == 1L) return(utils::head(ids, selection))
    if (all(selection <= length(ids))) return(unique(ids[selection]))
  } else if (is.character(selection) && length(selection) && all(selection %in% ids)) {
    return(unique(selection))
  }
  stop("Choose a pathway from the reported IDs or valid row numbers.",
       choiceExamples(as.character(ids)), call. = FALSE)
}

calcScore <- function(geneset, genelist, item, exponent) {
  genelist <- genelist[!duplicated(names(genelist))]
  geneset <- geneset %>%
    dplyr::filter(.[[1]] %in% item) %>%
    dplyr::pull(2) %>%
    as.character()
  geneset <- intersect(geneset, names(genelist))
  L <- length(genelist)
  Ls <- length(geneset)
  Nhit <- Nmiss <- numeric(L)
  hits <- names(genelist) %in% geneset
  Nhit[hits] <- abs(genelist[hits])^exponent
  NR <- sum(Nhit)
  if (!Ls || Ls == L) {
    stop("A running score requires pathway members and nonmembers in the saved ranking.", call. = FALSE)
  }
  if (NR == 0) Nhit[hits] <- 1 / Ls else Nhit <- Nhit / NR
  Nhit <- cumsum(Nhit)
  Nmiss[!hits] <- 1 / (L - Ls)
  Nmiss <- cumsum(Nmiss)
  score <- Nhit - Nmiss
  df <- data.frame(x = seq_along(score), runningScore = score,
                   position = as.integer(hits), gene = names(genelist))

  df$ymin <- 0
  df$ymax <- 0
  pos <- df$position == 1
  h <- diff(range(df$runningScore)) / 20
  df$ymin[pos] <- -h
  df$ymax[pos] <- h
  df$genelist <- genelist

  df$Description <- item
  return(df)
}


utils::globalVariables(c("NES", "qvalue", "group", "Description", "geom_line", "x", "y", "core_enriched_geneID", "geom_tile"))
