# Shared style and input checks for linked displays. All coordinates are data units.
compositeTheme <- function() {
  ggplot2::theme_minimal(base_size = 9, base_family = "Helvetica") +
    theme(panel.grid = element_blank(), axis.text = element_text(colour = "#25394B", size = 8),
          axis.title = element_text(colour = "#25394B", size = 9),
          plot.title = element_text(face = "bold", size = 11, colour = "#162F42"),
          plot.subtitle = element_text(colour = "#415468", size = 8, margin = margin(b = 6)),
          plot.caption = element_text(colour = "#415468", size = 8, hjust = 0),
          legend.position = "bottom", legend.title = element_text(size = 8),
          plot.margin = margin(5, 6, 4, 6))
}

checkPlotMatrix <- function(x) {
  invalid <- function(n) is.null(n) || anyNA(n) || any(!nzchar(trimws(n))) || anyDuplicated(n) > 0L
  if (!is.matrix(x) || !is.numeric(x) || !length(x) || any(is.infinite(x)) ||
      invalid(rownames(x)) || invalid(colnames(x))) {
    stop("Use a numeric gene-by-sample matrix with unique row and column names.", call. = FALSE)
  }
}

compositeFill <- function(values, colours, legend) {
  if (!any(is.finite(values))) stop("No observed values to plot.", call. = FALSE)
  if (length(colours) != 2L) stop("Supply low and high colours.", call. = FALSE)
  m <- max(abs(values), na.rm = TRUE)
  if (m == 0) m <- 1
  ggplot2::scale_fill_gradient2(name = legend, low = colours[1L], high = colours[2L],
    mid = "#FFFEFA", limits = c(-m, m), na.value = "#DAE0E5",
    guide = guide_colourbar(barwidth = unit(31, "mm"), barheight = unit(2.6, "mm")))
}

checkPlotTop <- function(top) {
  if (!is.numeric(top) || length(top) != 1L || !is.finite(top) || top < 1 || top != floor(top))
    stop("'top' must be a positive whole number.", call. = FALSE)
}

gseaHeatmap <- function(fit, tab, pathway, values, top, labels, colours, metric, title, legend) {
  checkPlotMatrix(values)
  checkPlotTop(top)
  if (is.null(pathway)) pathway <- tab$ID[1L]
  if (length(pathway) != 1L || !as.character(pathway) %in% tab$ID)
    stop("Use one reported pathway ID with 'heatmap'.", call. = FALSE)
  row <- tab[tab$ID == pathway, , drop = FALSE]
  gl <- fit$genelist
  if (nrow(row) != 1L || !is.data.frame(gl) || ncol(gl) < 2L || !nrow(gl) ||
      !is.numeric(gl[[2L]]) || anyNA(gl[[1L]]) || !is.data.frame(fit$geneset) ||
      length(fit$exponent) != 1L || !is.finite(as.numeric(fit$exponent)) ||
      !all(c("NES", "core_enriched_geneID", metric) %in% names(row)) ||
      anyDuplicated(gl[[1L]]) || any(!is.finite(gl[[2L]])) || is.unsorted(-gl[[2L]]))
    stop("Supply one genGSEA result with its original sorted ranks and leading edge.", call. = FALSE)
  ranks <- stats::setNames(gl[[2L]], gl[[1L]])
  curve <- calcScore(fit$geneset, ranks, pathway, as.numeric(fit$exponent))
  core <- strsplit(as.character(row$core_enriched_geneID), "/", fixed = TRUE)[[1L]]
  hits <- curve[curve$position == 1L, ]
  if (!length(core) || anyNA(core) || anyDuplicated(core) || !all(core %in% hits$gene) || !is.finite(row$NES))
    stop("Check the leading edge against the saved gene ranking.", call. = FALSE)
  hits$core <- hits$gene %in% core
  edge <- hits[hits$core, c("x", "gene")]
  edge$measured <- edge$gene %in% rownames(values)
  if (!any(edge$measured))
    stop("No leading-edge IDs match the heatmap row names. Use IDs from the saved ranking.", call. = FALSE)
  # Choose from the enriched end. Restore left-to-right order for negative ES.
  idx <- which(edge$measured)
  if (row$NES < 0) idx <- rev(idx)
  edge$shown <- seq_len(nrow(edge)) %in% utils::head(idx, top)
  shown <- edge[edge$shown, ]
  n <- nrow(shown)
  N <- length(ranks)
  width <- N / n
  shown$centre <- .5 + (seq_len(n) - .5) * width
  shown$label <- shown$gene
  if (!is.null(labels)) {
    if (!is.atomic(labels) || is.null(names(labels)) || anyDuplicated(names(labels)))
      stop("Use a uniquely named vector of gene labels.", call. = FALSE)
    names2 <- as.character(labels[shown$gene])
    use <- !is.na(names2) & nzchar(names2)
    shown$label[use] <- names2[use]
  }
  m <- values[shown$gene, , drop = FALSE]
  tiles <- data.frame(gene = rep(shown$gene, ncol(m)), centre = rep(shown$centre, ncol(m)),
    sample = factor(rep(colnames(m), each = n), levels = rev(colnames(m))), value = as.vector(m))
  accent <- "#087971"
  if (is.null(colours)) colours <- c("#255F9A", "#CB3E35")
  if (is.null(title)) title <- if ("Description" %in% names(row)) row$Description else pathway
  title <- stringr::str_wrap(gsub("_", " ", as.character(title)), 70)
  peak <- if (row$NES < 0) which.min(curve$runningScore) else which.max(curve$runningScore)
  if (("setSize" %in% names(row) && !isTRUE(nrow(hits) == row$setSize)) ||
      !setequal(core, hits$gene[if (row$NES < 0) hits$x > peak else hits$x <= peak]))
    stop("The saved leading edge does not match the running score.", call. = FALSE)
  if ("enrichmentScore" %in% names(row) &&
      !isTRUE(all.equal(curve$runningScore[peak], row$enrichmentScore, tolerance = 1e-4)))
    stop("The saved enrichment score does not match the ranks and gene set.", call. = FALSE)
  marks <- pretty(c(1, N), n = 5)
  xs <- scale_x_continuous(limits = c(.5, N + .5), expand = c(0, 0),
                           breaks = marks[marks > 0 & marks < N * .97])
  subtitle <- sprintf("NES  %.2f     %s  %s      |      %s ranked genes     %d hits     %d leading-edge genes",
    row$NES, metric, format(row[[metric]], digits = 3), format(N, big.mark = ","), nrow(hits), nrow(edge))
  score <- ggplot(curve, aes(.data$x, .data$runningScore)) +
    geom_hline(yintercept = 0, colour = "#8295A2", linewidth = .32) +
    ggplot2::geom_area(fill = "#D8EEE8", stat = "identity") +
    geom_vline(xintercept = peak, linetype = 3, linewidth = .36, colour = accent) +
    geom_line(colour = accent, linewidth = .65) +
    geom_point(data = curve[peak, ], colour = accent, size = 2) +
    xs + labs(title = title, subtitle = subtitle, x = NULL, y = "Enrichment score") +
    compositeTheme() + theme(panel.grid.major.y = element_line(colour = "#E4E9EC", linewidth = .25),
                             axis.text.x = element_blank(), plot.margin = margin(4, 6, 0, 6))
  ticks <- ggplot(hits) +
    geom_segment(aes(x = .data$x, xend = .data$x, y = 0, yend = 1, colour = .data$core),
                 linewidth = .28) + scale_colour_manual(values = c("FALSE" = "#94A3AE", "TRUE" = accent),
                 guide = "none") + xs + scale_y_continuous(expand = c(0, 0)) +
    labs(x = "Gene rank", y = NULL) + compositeTheme() +
    theme(axis.text.y = element_blank(), plot.margin = margin(0, 6, 0, 6))
  links <- ggplot(shown) +
    geom_segment(aes(x = .data$x, xend = .data$centre, y = 1, yend = 0),
                 colour = "#7CB8AD", linewidth = .27) + xs +
    scale_y_continuous(expand = c(0, 0)) + ggplot2::theme_void() +
    theme(plot.margin = margin(1, 6, 0, 6))
  heat <- ggplot(tiles, aes(.data$centre, .data$sample, fill = .data$value)) +
    geom_tile(width = width, height = 1, colour = "white", linewidth = .23) +
    scale_x_continuous(limits = c(.5, N + .5), expand = c(0, 0), breaks = shown$centre, labels = shown$label) +
    scale_y_discrete(expand = c(0, 0)) + compositeFill(tiles$value, colours, legend) +
    labs(x = NULL, y = NULL, caption = sprintf("%d of %d leading-edge genes shown in rank order.  %d absent from matrix.  %d missing cells.",
      n, nrow(edge), sum(!edge$measured), sum(is.na(tiles$value)))) +
    compositeTheme() + theme(axis.text.x = element_text(angle = 90, vjust = .5, hjust = 1, face = "italic"),
                             plot.margin = margin(0, 6, 4, 6))
  out <- patchwork::wrap_plots(score, ticks, links, heat, ncol = 1,
    heights = c(3.6, .36, .95, max(1.6, .4 * ncol(m))))
  attr(out, "plot_data") <- list(pathway = row, curve = curve, hits = hits, leading = edge,
                                 displayed = shown, tiles = tiles)
  out
}

carbonSteps <- function() {
  # Compact reaction order, including the aldolase branch and pyruvate junction.
  substrate <- c("Glucose", "Glucose 6-P", "Fructose 6-P", "Fructose 1,6-BP", "DHAP",
    "Glyceraldehyde 3-P", "1,3-BPG", "3-PG", "2-PG", "PEP", "Pyruvate", "Pyruvate",
    "Pyruvate", "Acetyl-CoA + OAA", "Citrate", "Isocitrate", "2-Oxoglutarate",
    "Succinyl-CoA", "Succinate", "Fumarate", "Malate")
  product <- c("Glucose 6-P", "Fructose 6-P", "Fructose 1,6-BP", "GAP + DHAP", "GAP",
    "1,3-BPG", "3-PG", "2-PG", "PEP", "Pyruvate", "Lactate", "Oxaloacetate",
    "Acetyl-CoA", "Citrate", "Isocitrate", "2-Oxoglutarate", "Succinyl-CoA",
    "Succinate", "Fumarate", "Malate", "Oxaloacetate")
  genes <- strsplit(c("HK1 HK2 HK3 GCK","GPI","PFKL PFKM PFKP","ALDOA ALDOB ALDOC","TPI1",
    "GAPDH","PGK1","PGAM1 PGAM2","ENO1 ENO2","PKM PKLR","LDHA LDHB","PC",
    "PDHA1 PDHB DLAT DLD","CS","ACO2","IDH2 IDH3A IDH3B IDH3G","OGDH DLST DLD",
    "SUCLG1 SUCLG2 SUCLA2","SDHA SDHB SDHC SDHD","FH","MDH2"), " ")
  i <- rep(seq_along(genes), lengths(genes))
  data.frame(gene = unlist(genes), pathway = rep(c("Glycolysis","Pyruvate","TCA cycle"),
             c(10,3,8))[i], from = substrate[i], to = product[i])
}

#' Align pathway reactions with enzyme expression
#'
#' @param pathway Optional organism-specific KEGG ID, e.g. "mmu00071".
#'   With this argument supply exact species-specific gene symbols, Entrez
#'   IDs or prefixed KEGG gene IDs. Use one input row per gene.
#' @param cache Directory for personal copies of KEGG XML, text and optional PNG.
#' @param offline If TRUE, require all KEGG files locally without a network request.
#' @param layout For KEGG IDs the default draws gene-linked reactions. Use
#'   "native" to overlay individual effects on the KEGG image. The native
#'   layout encodes effect sizes only. Without a KEGG ID use "panel" for a vertical glycolysis map and a TCA ring.
#'   Use short column names (e.g. KO / WT), up to six contrasts and the
#'   built-in steps. Export at about 105 by 202 mm. Crosses denote adjusted
#'   P below cutoff, dashes mark missing effects and circles mark missing P.
#' @param x Differential expression table, named numeric log2 fold changes,
#'   or a numeric log2 fold-change matrix with genes in rows and contrasts in columns.
#'   DESeq2 results and edgeR topTags objects are also accepted.
#' @param padj Optional adjusted P matrix for matrix inputs. As a shortcut,
#'   the second argument can instead be a KEGG ID, as in
#'   \code{plotPathway(deg, "mmu00071")}.
#' @param steps Optional data frame in reaction order with columns gene, pathway,
#'   from and to. Defaults to selected human or mouse enzymes of glycolysis,
#'   pyruvate metabolism and the TCA cycle. Symbols match ignoring case.
#' @param cutoff Mark adjusted P values strictly below this threshold.
#' @param colour Low and high colours, centred at zero.
#' @param title Figure title.
#' @return Editable ggplot with aligned tiles in the plot_data attribute.
#' @details Supply one row per gene and comparison. Use a gene, symbol,
#'   gene_id or EntrezID column or gene IDs as row names. Use log2FC,
#'   log2FoldChange, logFC (base 2) or avg_log2FC for effects. Optional
#'   adjusted P columns include padj, p_adjust, FDR, adj.P.Val and p_val_adj.
#'   Raw P values are never used as adjusted P values. An optional contrast,
#'   comparison, group or cluster column defines the display order by first
#'   appearance. Missing combinations stay missing. Keep just one candidate
#'   column for each role. For KEGG, install xml2 and optionally png for native layout.
#'   On a cache miss only the public pathway ID is used in KEGG requests.
#'   Reuse a directory for offline work or choose a new directory to refresh.
#'   Respect KEGG terms of use. Keep cached files for personal use.
#'   Default KEGG layout groups gene-linked KGML reactions by enzyme set,
#'   retaining named substrates and products. Arrows reflect the source
#'   direction, not flux. Native layout places a heatmap over each gene box.
#'   Compare columns within a node using the gene key, and rows by contrast.
#'   The enlarged native key has genes in rows and contrasts in columns.
#'   Match \code{attr(p, "key_tiles")} by index, kegg and contrast.
#'   In the reaction layout one bracket can span two adjacent blocks with
#'   the same contrasts. Match \code{attr(p, "reaction_tiles")} to
#'   \code{attr(p, "reaction_rows")} by group.
#'   Inspect \code{attr(p, "pathway")} for nodes, reactions and checksums,
#'   \code{attr(p, "node_tiles")} for native positions and
#'   \code{attr(p, "size_mm")} for suggested export dimensions.
#'   The built-in map is used when pathway and steps are omitted.
#'   Arrows indicate the order shown. Transcript changes alone cannot
#'   determine metabolic flux. An enzyme can appear in multiple reactions.
#'   Missing genes are retained in grey. A filled dot marks significance and
#'   an open circle indicates a missing adjusted P for an observed effect.
#'   The default map recognizes Gpi1, Pcx and Fh1 when GPI, PC and FH
#'   are absent. Use one species per matrix. For a full map export at
#'   about 183 by 235 mm.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#plotpathway}{Online function guide}
#' @examples
#' deg <- data.frame(gene = c("HK2", "GPI"), log2FC = c(-1, 0.2), padj = c(.01, .6))
#' plotPathway(deg)
#' x <- matrix(c(-1, 0.2, 1, 0.6), 2, dimnames = list(c("HK2", "GPI"), c("A","B")))
#' steps <- data.frame(gene = rownames(x), pathway = "Glycolysis",
#'                     from = c("Glucose","G6P"), to = c("G6P","F6P"))
#' plotPathway(x, steps = steps)
#' plotPathway(x, layout = "panel")
#' @export
plotPathway <- function(x, padj = NULL, steps = NULL, cutoff = .05,
                        colour = c("#255F9A","#CC4234"), title = NULL,
                        layout = c("default", "panel", "native"), pathway = NULL,
                        cache = file.path(tools::R_user_dir("genekitr", "cache"), "kegg"),
                        offline = FALSE) {
  layout <- match.arg(layout)
  if (is.character(padj) && is.null(dim(padj)) && length(padj) == 1L) {
    if (!is.null(pathway)) stop("Supply the KEGG pathway ID only once.", call. = FALSE)
    pathway <- unname(padj)
    padj <- NULL
  }
  if (!is.matrix(x)) {
    if (!is.null(padj))
      stop("Include adjusted P values in the table or supply two matrices.", call. = FALSE)
    input <- pathwayInput(x, !is.null(pathway))
    x <- input$x
    padj <- input$padj
  }
  if (!is.null(pathway)) {
    if (!is.null(steps) || layout=="panel") stop("Use pathway without steps or the built-in panel.")
    checkPlotMatrix(x)
    return(pathwayKegg(x,padj,cutoff,colour,title,layout,pathway,cache,offline))
  }
  if (layout=="native") stop("Supply a KEGG pathway ID for native layout.")
  if (layout == "panel" && !is.null(steps))
    stop("Use the default layout for custom steps.", call. = FALSE)
  checkPlotMatrix(x)
  default <- is.null(steps)
  if (default) {
    steps <- carbonSteps()
    alternatives <- c(GPI = "Gpi1", PC = "Pcx", FH = "Fh1")
    for (key in names(alternatives)) {
      if (!key %in% toupper(rownames(x)) && toupper(alternatives[[key]]) %in% toupper(rownames(x)))
        steps$gene[steps$gene == key] <- alternatives[[key]]
    }
  }
  if (!is.data.frame(steps) || !nrow(steps) || !all(c("gene","pathway","from","to") %in% names(steps)))
    stop("Supply reaction steps with gene, pathway, from and to columns.", call. = FALSE)
  steps <- data.frame(lapply(steps[c("gene","pathway","from","to")], as.character))
  if (anyNA(steps) || any(!nzchar(trimws(unlist(steps)))) ||
      anyDuplicated(transform(steps, gene = toupper(steps$gene))) ||
      anyDuplicated(toupper(rownames(x))))
    stop("Use complete reaction rows and unique gene names within each step.", call. = FALSE)
  if (!is.numeric(cutoff) || length(cutoff) != 1L || !is.finite(cutoff) || cutoff <= 0 || cutoff > 1)
    stop("Choose a cutoff in (0, 1].", call. = FALSE)
  if (!is.null(padj)) {
    checkPlotMatrix(padj)
    if (!setequal(rownames(x), rownames(padj)) || !setequal(colnames(x), colnames(padj)) ||
        any(padj < 0 | padj > 1, na.rm = TRUE))
      stop("Supply adjusted P values in [0, 1] with matching names.", call. = FALSE)
    padj <- padj[rownames(x), colnames(x), drop = FALSE]
  }
  row <- match(toupper(steps$gene), toupper(rownames(x)))
  steps$matched <- rownames(x)[row]
  steps$label <- ifelse(is.na(row), steps$gene, steps$matched)
  key <- paste(steps$pathway, steps$from, steps$to, sep = "\r")
  start <- !duplicated(key)
  if (!identical(start, c(TRUE, key[-1L] != key[-length(key)])))
    stop("Keep all enzymes for a reaction together.", call. = FALSE)
  steps$y <- -seq_along(row) - cumsum(start)*.42
  steps$mid <- as.numeric(stats::ave(steps$y, key, FUN = mean))
  # Each group label is repeated only when a new pathway starts.
  rx <- steps[start, ]
  rx$end <- steps$y[!duplicated(key, fromLast = TRUE)] - .71
  rx$first <- c(TRUE, rx$pathway[-1L] != rx$pathway[-nrow(rx)])
  k <- ncol(x)
  pos <- seq(0, 1, length.out = k + 1L)
  pos <- (pos[-1L] + pos[-length(pos)]) / 2
  tiles <- steps[rep(seq_along(row), k), ]
  tiles$contrast <- rep(colnames(x), each = length(row))
  tiles$x <- rep(pos, each = length(row))
  tiles$value <- as.vector(x[row, , drop = FALSE])
  tiles$padj <- if (is.null(padj)) NA_real_ else as.vector(padj[row, , drop = FALSE])
  tiles$significant <- !is.na(tiles$value) & !is.na(tiles$padj) & tiles$padj < cutoff
  if (layout == "panel") {
    p <- panelCarbon(tiles, colour, cutoff, !is.null(padj)) + labs(title = title)
    attr(p, "plot_data") <- tiles
    return(p)
  }
  if (is.null(title)) title <- if (default) "Glycolysis and the TCA cycle" else "Enzyme expression"
  note <- c(if (!is.null(padj)) paste("Dot = adjusted P <", cutoff),
            if (anyNA(tiles$value)) "Grey = missing log2FC",
            if (!is.null(padj) && any(!is.na(tiles$value) & is.na(tiles$padj))) "Ring = missing adjusted P")
  p <- ggplot() +
    geom_segment(data = rx, aes(x = -2.14, xend = 1, y = .data$end, yend = .data$end),
                 colour = "#E0E7EB", linewidth = .23) +
    geom_text(data = rx[rx$first, ], aes(x = -2.13, y = .data$mid, label = .data$pathway),
              hjust = 0, fontface = "bold", size = 2.85, colour = "#087971") +
    geom_text(data = rx, aes(x = -1.08, y = .data$mid, label = .data$from),
              hjust = 1, colour = "#18354A", size = 2.8) +
    geom_segment(data = rx, aes(x = -1.04, xend = -.94, y = .data$mid, yend = .data$mid),
                 arrow = grid::arrow(length = unit(1.35,"mm"), type = "closed"),
                 colour = "#087971", linewidth = .37) +
    geom_text(data = rx, aes(x = -.9, y = .data$mid, label = .data$to),
              hjust = 0, colour = "#18354A", size = 2.8) +
    geom_text(data = steps, aes(x = -.045, y = .data$y, label = .data$label),
              hjust = 1, fontface = "italic", size = 2.7, colour = "#243A4E") +
    geom_tile(data = tiles, aes(.data$x, .data$y, fill = .data$value),
              width = 1/k, height = 1, linewidth = .22, colour = "white") +
    geom_text(data = tiles[is.na(tiles$value), ], aes(.data$x,.data$y), label = "-",
              size = 2.7, colour = "#586D79") +
    geom_point(data = tiles[tiles$significant, ], aes(.data$x,.data$y), size = 1.2,
               shape = 21, fill = "#182836", colour = "white", stroke = .27) +
    compositeFill(tiles$value, colour, "log2 fold change") +
    scale_x_continuous(position = "top", limits = c(-2.16, 1), expand = c(0,0),
      breaks = c(-1.97, -1.27, -.7, -.17, pos),
      labels = c("Pathway", "Substrate", "Product", "Gene", stringr::str_wrap(colnames(x), max(5, floor(31/k))))) +
    scale_y_continuous(expand = expansion(add = .1)) +
    labs(title = title, subtitle = paste(note, collapse = "     /     "), x = NULL, y = NULL,
         caption = "Arrows show reaction order. Expression alone cannot establish flux.") +
    compositeTheme() + theme(axis.text.y = element_blank(), axis.text.x = element_text(face = "bold", size = 7.5, lineheight = .98))
  if (!is.null(padj)) {
    p <- p + geom_point(data = tiles[!is.na(tiles$value) & is.na(tiles$padj), ],
      aes(.data$x,.data$y), shape = 1, size = 1.35, stroke = .35)
  }
  attr(p, "plot_data") <- tiles
  p
}

volcanoTerms <- function(de, enrich, metric, cutoff, effect, colours, top, labels, size, alpha, title, x_limit, layout) {
  checkPlotTop(top)
  if (!is.data.frame(de) || !is.numeric(cutoff) || length(cutoff) != 1L ||
      !is.finite(cutoff) || cutoff <= 0 || cutoff >= 1 || !is.numeric(effect) ||
      length(effect) != 1L || !is.finite(effect) || effect < 0)
    stop("Supply a DE table, a P cutoff in (0, 1) and a nonnegative effect cutoff.", call. = FALSE)
  getCol <- function(options) {
    i <- match(options, tolower(names(de)), nomatch = 0L)
    if (!any(i > 0L)) stop("Missing DE column. Expected ", options[1L], ".", call. = FALSE)
    de[[i[i > 0L][1L]]]
  }
  d <- data.frame(gene = as.character(getCol(c("gene","gene_id","symbol","ensembl","entrezid"))),
    fc = getCol(c("logfc","log2fc","log2foldchange","log_fc")),
    p = getCol(if (metric == "pvalue") c("pvalue","p_value","p.val") else
      c("p.adjust","padj","p_adjust","adj.p.val","fdr","qvalue")))
  if (!is.numeric(d$fc) || !is.numeric(d$p) || any(d$p < 0 | d$p > 1, na.rm = TRUE))
    stop("Use numeric effects and P values between 0 and 1.", call. = FALSE)
  d <- d[is.finite(d$fc) & is.finite(d$p) & !is.na(d$gene) & nzchar(d$gene), ]
  if (!nrow(d) || anyDuplicated(d$gene))
    stop("Supply one contrast with one complete row per gene.", call. = FALSE)
  d$side <- ifelse(d$p < cutoff & abs(d$fc) > effect, ifelse(d$fc > 0, "up", "down"), "other")
  automatic <- is.list(enrich) && is.data.frame(enrich$geneset)
  if (automatic) {
    use <- d$side != "other"
    if (!any(use)) stop("No genes pass both thresholds.", call. = FALSE)
    enrich <- genORA(d$gene[use], enrich, group_list = d$side[use], universe = d$gene,
                     p_cutoff = 1, q_cutoff = 1)
  }
  mapping <- attr(enrich, "id_mapping", exact = TRUE)
  if (is.data.frame(enrich) && "Cluster" %in% names(enrich))
    enrich <- split(enrich, tolower(enrich$Cluster))
  if (!is.list(enrich) || !length(enrich) || is.null(names(enrich)) ||
      anyDuplicated(names(enrich)) || !all(names(enrich) %in% c("down","up")))
    stop("Supply a gene-set collection or name the two ORA tables 'down' and 'up'.", call. = FALSE)
  terms <- lapply(c("down","up"), function(dir) {
    z <- enrich[[dir]]
    if (is.null(z) || (is.data.frame(z) && !nrow(z))) return(NULL)
    if (!is.data.frame(z) || !all(c("Description","p.adjust") %in% names(z)) ||
        !is.numeric(z$p.adjust) || any(z$p.adjust < 0 | z$p.adjust > 1, na.rm = TRUE))
      stop("Each ORA table needs Description and p.adjust.", call. = FALSE)
    z <- z[is.finite(z$p.adjust) & z$p.adjust < cutoff, , drop = FALSE]
    if (!nrow(z)) return(NULL)
    if (!any(d$side == dir)) stop("No matching DE genes for the ", dir, " enrichment.", call. = FALSE)
    z <- utils::head(z[order(z$p.adjust, z$Description), , drop = FALSE], top)
    if ("geneID_input" %in% names(z)) {
      members <- unlist(strsplit(as.character(z$geneID_input), "/", fixed = TRUE))
      if (!all(members %in% d$gene[d$side == dir]))
        stop("Check the ", dir, " ORA genes against the DE contrast and thresholds.", call. = FALSE)
    }
    z$side <- dir
    z
  })
  neglog <- function(p) -log10(pmax(p, .Machine$double.xmin))
  xmax <- max(c(1, unlist(lapply(terms, function(z) neglog(z$p.adjust)))))
  bar <- function(dir, z) {
    n <- sum(d$side == dir)
    main <- paste0(if (dir == "up") "Upregulated" else "Downregulated", "   /   ", n, " genes")
    if (is.data.frame(mapping) && all(c("group","used","gene_id","input_id","role") %in% names(mapping))) {
      fg <- mapping[which(mapping$role == "foreground" & tolower(mapping$group) == dir), ]
      if (nrow(fg)) {
        if (!setequal(fg$input_id, d$gene[d$side == dir]))
          stop("Check the ", dir, " ORA foreground against the DE contrast and thresholds.", call. = FALSE)
        main <- paste0(main, "   /   ", length(unique(fg$gene_id[fg$used])), " in ORA")
      }
    }
    p <- ggplot() + compositeTheme() +
      theme(plot.title = element_text(colour = colours[[dir]], size = 10),
            axis.text.y = element_blank()) +
      scale_x_continuous(limits = c(0, xmax*1.02), expand = c(0, 0)) +
      labs(title = main, x = "-log10(adjusted P)", y = NULL)
    if (is.null(z)) return(p + ggplot2::annotate("text", x = 0, y = 1, hjust = 0, size = 2.8,
      label = if (!n) "No genes pass both cutoffs" else if (!automatic && is.null(enrich[[dir]])) "No results supplied" else "No terms pass the cutoff"))
    z$pos <- rev(seq_len(nrow(z)))
    z$label <- stringr::str_wrap(z$Description, 53)
    p + geom_col(data = z, aes(x = neglog(.data$p.adjust), y = .data$pos - .31),
                 orientation = "y", width = .19, fill = colours[[dir]], alpha = .9) +
      geom_text(data = z, aes(y = .data$pos + .12, label = .data$label), x = 0,
                hjust = 0, size = 2.7, lineheight = .96, colour = "#172E41") +
      scale_y_continuous(limits = c(.5, nrow(z)+.5), expand = c(0,0))
  }
  d <- d[order(d$side != "other"), ]
  d$height <- neglog(d$p)
  span <- max(abs(d$fc), effect, .1)*1.08
  if (!is.null(x_limit)) {
    if (!is.numeric(x_limit) || length(x_limit) != 1L || !is.finite(x_limit) || x_limit <= effect)
      stop("Use an x_limit larger than the effect cutoff.", call. = FALSE)
    span <- x_limit
  }
  d$outside <- abs(d$fc) > span
  if (layout == "panel") {
    # Validate the saved ORA foreground in the same way as the default layout.
    for (dir in c("down", "up")) {
      if (is.data.frame(mapping) && all(c("group","role","input_id") %in% names(mapping))) {
        fg <- mapping[which(mapping$role == "foreground" & tolower(mapping$group) == dir), ]
        if (nrow(fg) && !setequal(fg$input_id, d$gene[d$side == dir]))
          stop("Check the ", dir, " ORA foreground against the DE contrast and thresholds.", call. = FALSE)
      }
    }
    data <- list(points = d, down = terms[[1]], up = terms[[2]], enrichment = enrich)
    p <- panelVolcano(data, metric, cutoff, effect, span, colours, size, alpha, labels) +
      labs(title = title)
    attr(p, "plot_data") <- data
    return(p)
  }
  p <- ggplot(d[!d$outside, ], aes(.data$fc, .data$height)) +
    geom_hline(yintercept = -log10(cutoff), linetype = 2, linewidth = .3, colour = "#677889") +
    geom_vline(xintercept = unique(c(-effect,effect)), linetype = 2, linewidth = .3, colour = "#677889") +
    geom_point(aes(colour = .data$side), size = size, alpha = alpha, stroke = 0) +
    scale_colour_manual(values = colours, guide = "none") +
    scale_x_continuous(limits = c(-span,span), expand = c(0,0)) +
    scale_y_continuous(expand = expansion(mult = c(.015,.15))) +
    labs(x = "log2 fold change", y = if (metric == "pvalue") "-log10(P)" else "-log10(adjusted P)",
      caption = sprintf("%d genes tested    /    %d rows excluded    /    %s < %g    /    |log2FC| > %g",
                        nrow(d), nrow(de)-nrow(d), metric, cutoff, effect)) +
    compositeTheme() + theme(panel.grid.major.y = element_line(colour = "#EBEEF0", linewidth = .25))
  if (any(d$outside)) {
    p <- p + labs(caption = paste0(p$labels$caption, "    /    ", sum(d$outside), " outside view"))
  }
  lab <- d[!d$outside & d$gene %in% labels, ]
  if (nrow(lab)) {
    if (!requireNamespace("ggrepel", quietly = TRUE)) stop("Install ggrepel for gene labels.", call. = FALSE)
    p <- p + geom_point(data = lab, aes(colour = .data$side), size = 1.4) +
      ggrepel::geom_text_repel(data = lab, aes(label = .data$gene), size = 2.8,
      nudge_x = ifelse(lab$fc < 0, -.18, .18)*span, direction = "y", force_pull = 0,
      fontface = "italic", max.overlaps = Inf, seed = 1, max.time = 2, min.segment.length = 0,
      segment.size = .25, segment.colour = "#697B85", box.padding = .4)
  }
  out <- patchwork::wrap_plots(A = bar("down",terms[[1]]), B = bar("up",terms[[2]]), C = p,
    design = "AB\nCC", heights = c(1,2.45)) +
    patchwork::plot_annotation(title = title, theme = compositeTheme())
  attr(out, "plot_data") <- list(points = d, down = terms[[1]], up = terms[[2]], enrichment = enrich)
  out
}
