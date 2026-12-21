# Figure designs drafted by Claude for the worked guides.
library(ggplot2)

style_pathway_scores <- function(p, paired = FALSE) {
  stopifnot(inherits(p, "ggplot"),
            all(c("sample", "pathway", "score") %in% names(p$data)))

  base_size <- 16
  ink <- "grey15"
  minus <- "\u2212"

  # Group header for each column. It is computed inside the facet spec, so p$data is not changed.
  header <- if (paired) {
    vars(group = rep(paste0("Paired difference (Treated ", minus, " Control)"),
                     length(sample)))
  } else {
    vars(group = factor(ifelse(startsWith(as.character(sample), "T"),
                               "Treated", "Control"),
                        levels = c("Control", "Treated")))
  }

  q <- p +
    # Keep the fill scale and clarify cell boundaries.
    geom_tile(aes(x = sample, y = pathway), inherit.aes = FALSE,
              fill = NA, colour = "white", linewidth = 0.6)

  if (inherits(p$facet, "FacetNull")) {
    q <- q + facet_grid(cols = header, scales = "free_x", space = "free_x")
  }
  if (is.null(p$scales$get_scales("x"))) q <- q + scale_x_discrete(expand = c(0, 0))
  if (is.null(p$scales$get_scales("y"))) q <- q + scale_y_discrete(expand = c(0, 0))

  if (paired) {
    # Signed values in each cell. Text colour comes from the brightness of the cell's
    # actual fill under the existing scale. If that fails, it falls back to |score|.
    label_cols <- function(d) {
      s <- d$score
      fills <- tryCatch({
        sc <- ggplot_build(p)$plot$scales$get_scales("fill")
        sc$map(s)
      }, error = function(e) NULL)
      if (is.null(fills) || length(fills) != length(s) || anyNA(fills)) {
        lim <- max(abs(s), na.rm = TRUE)
        return(ifelse(abs(s) >= 0.55 * lim, "white", ink))
      }
      rgb <- grDevices::col2rgb(fills) / 255
      lum <- 0.2126 * rgb[1, ] + 0.7152 * rgb[2, ] + 0.0722 * rgb[3, ]
      ifelse(lum < 0.5, "white", ink)
    }
    q <- q +
      geom_text(
        data = function(d) {
          d$lab_txt <- sub("^-", minus, sprintf("%+.2f", d$score))
          d$lab_col <- label_cols(d)
          d
        },
        aes(x = sample, y = pathway, label = lab_txt, colour = lab_col),
        inherit.aes = FALSE, size = 14 / .pt, show.legend = FALSE
      ) +
      scale_colour_identity()
  }

  q +
    labs(x = NULL, y = NULL, title = NULL, subtitle = NULL, caption = NULL,
         fill = if (paired) paste0("\u0394 GSVA score (T ", minus, " C)") else "GSVA score") +
    guides(fill = guide_colourbar(direction = "horizontal", display = "rectangles")) +
    theme_minimal(base_size = base_size) +
    theme(
      plot.background   = element_rect(fill = "white", colour = NA),
      panel.background  = element_rect(fill = "white", colour = NA),
      panel.grid        = element_blank(),
      panel.border      = element_blank(),
      panel.spacing.x   = unit(6, "pt"),
      axis.ticks        = element_blank(),
      axis.text.x       = element_text(colour = ink, size = base_size - 0.5,
                                       margin = margin(t = 2)),
      axis.text.y       = element_text(colour = ink, size = base_size - 0.5,
                                       hjust = 1, margin = margin(r = 3)),
      strip.background  = element_blank(),
      strip.text        = element_text(colour = ink, face = "bold",
                                       size = base_size, margin = margin(b = 3)),
      legend.position   = "bottom",
      legend.direction  = "horizontal",
      legend.justification = "center",
      legend.title      = element_text(colour = ink, size = base_size - 0.5),
      legend.title.position = "top",
      legend.text       = element_text(colour = ink, size = base_size - 1.5),
      legend.key.width  = unit(42, "pt"),
      legend.key.height = unit(9, "pt"),
      legend.ticks      = element_line(colour = "white", linewidth = 0.3),
      legend.frame      = element_blank(),
      legend.margin     = margin(0, 0, 0, 0),
      legend.box.spacing = unit(4, "pt"),
      plot.margin       = margin(4, 6, 4, 4)
    )
}

plot_ora_coverage <- function(data) {
  if (!is.data.frame(data)) stop("`data` must be a data frame.")
  required <- c("term_id", "tested_size", "input_overlap")
  missing_cols <- setdiff(required, names(data))
  if (length(missing_cols) > 0) {
    stop("Missing required column(s): ", paste(missing_cols, collapse = ", "))
  }
  if (nrow(data) == 0) stop("`data` has no rows.")
  if (!is.numeric(data$tested_size) || !is.numeric(data$input_overlap)) {
    stop("`tested_size` and `input_overlap` must be numeric.")
  }

  terms <- as.character(data$term_id)
  n <- nrow(data)

  lab_tested <- "Tested members"
  lab_hits   <- "Selected hits"

  # Long format built from the source values (no recomputation or rounding)
  long <- data.frame(
    term_id = factor(rep(terms, times = 2), levels = rev(unique(terms))),
    measure = factor(
      rep(c(lab_tested, lab_hits), each = n),
      # dodge order: first level drawn at bottom, so tested sits above hits
      levels = c(lab_hits, lab_tested)
    ),
    count = c(data$tested_size, data$input_overlap),
    stringsAsFactors = FALSE
  )
  long$label <- ifelse(is.na(long$count), "NA", as.character(long$count))

  xmax <- suppressWarnings(max(long$count, na.rm = TRUE))
  if (!is.finite(xmax) || xmax <= 0) xmax <- 1

  x_breaks <- if (xmax <= 10) seq(0, ceiling(xmax), by = 1) else pretty(c(0, xmax))
  x_upper  <- max(x_breaks) + max(0.45, 0.08 * max(x_breaks))

  fill_vals <- c("#B9C4CF", "#1F4E79")
  names(fill_vals) <- c(lab_tested, lab_hits)

  dodge <- position_dodge(width = 0.78)

  ggplot(long, aes(x = count, y = term_id, fill = measure)) +
    geom_col(
      position = dodge, width = 0.72,
      colour = NA, na.rm = TRUE
    ) +
    geom_text(
      aes(label = label),
      position = dodge,
      hjust = -0.45, vjust = 0.5,
      size = 15 / .pt, colour = "grey15",
      na.rm = TRUE
    ) +
    scale_x_continuous(
      name = "Genes (count)",
      breaks = x_breaks,
      limits = c(0, x_upper),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_discrete(name = NULL) +
    scale_fill_manual(
      values = fill_vals,
      breaks = c(lab_tested, lab_hits),
      name = NULL
    ) +
    labs(
      title = "Tested genes and selected hits"
    ) +
    theme_minimal(base_size = 16) +
    theme(
      plot.background    = element_rect(fill = "white", colour = NA),
      panel.background   = element_rect(fill = "white", colour = NA),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_line(colour = "grey88", linewidth = 0.35),
      axis.line.x        = element_line(colour = "grey30", linewidth = 0.4),
      axis.ticks.x       = element_line(colour = "grey30", linewidth = 0.4),
      axis.ticks.length.x = unit(2.5, "pt"),
      axis.text.y        = element_text(size = 16, colour = "grey10", face = "bold",
                                        margin = margin(r = 4)),
      axis.text.x        = element_text(size = 15, colour = "grey20"),
      axis.title.x       = element_text(size = 15, colour = "grey15",
                                        margin = margin(t = 4)),
      plot.title         = element_text(size = 17, face = "bold", colour = "grey5",
                                        margin = margin(b = 2)),
      plot.title.position = "plot",
      legend.position    = "top",
      legend.justification = "left",
      legend.direction   = "horizontal",
      legend.text        = element_text(size = 15, colour = "grey15",
                                        margin = margin(r = 10, l = 3)),
      legend.key.size    = unit(9, "pt"),
      legend.margin      = margin(0, 0, 0, 0),
      legend.box.spacing = unit(3, "pt"),
      plot.margin        = margin(6, 10, 5, 6)
    )
}

plot_go_grouping <- function(data) {
  need <- c("term", "adjusted_p", "decision", "extra_hits")
  stopifnot(is.data.frame(data), all(need %in% names(data)))
  d <- data
  d$term <- factor(d$term, levels = rev(unique(as.character(d$term))))
  d$decision <- factor(d$decision, levels = c("Representative", "Grouped"))
  d$score <- -log10(d$adjusted_p)
  # Use the exact source P values in labels, without rounding
  d$label <- paste0("adj. P = ", as.character(d$adjusted_p))
  off <- max(d$score, na.rm = TRUE) * 0.04

  ggplot(d, aes(score, term)) +
    geom_segment(aes(x = 0, xend = score, yend = term),
                 colour = "grey70", linewidth = 0.4) +
    geom_point(aes(shape = decision, fill = decision),
               size = 3, stroke = 0.5, colour = "grey15") +
    geom_text(aes(x = score + off, label = label),
              hjust = 0, size = 15 / .pt, colour = "grey20") +
    scale_shape_manual(values = c(Representative = 21, Grouped = 24),
                       name = NULL, drop = FALSE) +
    scale_fill_manual(values = c(Representative = "#2F5D8A", Grouped = "white"),
                      name = NULL, drop = FALSE) +
    scale_x_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.75))) +
    labs(x = expression(-log[10]~"(adjusted P)"), y = NULL) +
    theme_classic(base_size = 16) +
    theme(
      plot.background = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      axis.line = element_line(colour = "grey40", linewidth = 0.3),
      axis.ticks = element_line(colour = "grey40", linewidth = 0.3),
      axis.text = element_text(colour = "grey15"),
      legend.position = "top",
      legend.justification = "left",
      legend.margin = margin(0, 0, 0, 0),
      plot.margin = margin(4, 8, 4, 4)
    )
}

plot_tissue_expression <- function(data) {
  stopifnot(is.data.frame(data), all(c("tissue", "median_tpm") %in% names(data)))

  d <- data.frame(
    tissue     = as.character(data$tissue),
    median_tpm = as.numeric(data$median_tpm),
    stringsAsFactors = FALSE
  )
  d <- d[!is.na(d$tissue) & is.finite(d$median_tpm), , drop = FALSE]
  stopifnot(nrow(d) > 0, all(d$median_tpm >= 0))

  # Rank from highest to lowest and keep the six highest medians
  d <- d[order(-d$median_tpm), , drop = FALSE]
  d <- d[seq_len(min(6L, nrow(d))), , drop = FALSE]
  d$tissue <- factor(d$tissue, levels = rev(unique(d$tissue)))
  d$label  <- formatC(d$median_tpm, format = "f", digits = 1)

  x_max <- max(d$median_tpm)
  x_lim <- if (x_max > 0) x_max * 1.18 else 1

  wrap_labels <- function(x) {
    vapply(strwrap(x, width = 25, simplify = FALSE), paste, character(1), collapse = "\n")
  }

  ggplot(d, aes(x = median_tpm, y = tissue)) +
    geom_segment(aes(x = 0, xend = median_tpm, yend = tissue),
                 colour = "grey78", linewidth = 0.7) +
    geom_point(size = 3, colour = "#2F4B7C") +
    geom_text(aes(label = label), hjust = -0.4, size = 16 / .pt, colour = "grey15") +
    scale_x_continuous(
      name   = "Median TPM",
      limits = c(0, x_lim),
      expand = expansion(mult = c(0, 0.01))
    ) +
    scale_y_discrete(labels = wrap_labels) +
    labs(
      title    = "TP53 expression in GTEx v8",
      subtitle = "Six categories with the highest median TPM",
      y        = NULL
    ) +
    coord_cartesian(clip = "off") +
    theme_minimal(base_size = 16) +
    theme(
      plot.background     = element_rect(fill = "white", colour = NA),
      panel.background    = element_rect(fill = "white", colour = NA),
      panel.grid.major.y  = element_blank(),
      panel.grid.minor    = element_blank(),
      panel.grid.major.x  = element_line(colour = "grey92", linewidth = 0.3),
      axis.line.x         = element_line(colour = "grey40", linewidth = 0.3),
      axis.ticks.x        = element_line(colour = "grey40", linewidth = 0.3),
      axis.text.y         = element_text(colour = "grey10", size = 15, lineheight = 0.9),
      axis.text.x         = element_text(colour = "grey25", size = 11),
      axis.title.x        = element_text(colour = "grey10", size = 15, margin = margin(t = 6)),
      plot.title          = element_text(face = "bold", size = 17, colour = "grey10"),
      plot.subtitle       = element_text(size = 14, colour = "grey35", margin = margin(b = 8)),
      plot.title.position = "plot",
      plot.margin         = margin(8, 18, 6, 6)
    )
}

plot_peak_coverage <- function(data) {
  need <- c("unit", "total", "with_peak")
  miss <- setdiff(need, names(data))
  if (length(miss)) stop("Missing column(s): ", paste(miss, collapse = ", "))

  d <- data.frame(
    unit      = as.character(data$unit),
    total     = data$total,
    with_peak = data$with_peak,
    stringsAsFactors = FALSE
  )
  if (anyNA(d) || any(d$total <= 0) || any(d$with_peak < 0) ||
      any(d$with_peak > d$total)) {
    stop("Each row needs 0 <= with_peak <= total and total > 0.")
  }

  d$frac  <- d$with_peak / d$total
  d$label <- sprintf("%d of %d", d$with_peak, d$total)
  d$unit  <- factor(d$unit, levels = rev(unique(d$unit)))  # keep source order, top to bottom

  ink  <- "#2F4B66"
  rule <- "grey86"

  ggplot(d, aes(y = unit)) +
    geom_col(aes(x = 1), width = 0.46, fill = "grey93") +          # denominator track (100%)
    geom_col(aes(x = frac), width = 0.46, fill = ink) +             # fraction with a peak
    geom_text(aes(x = 0.03, label = label), hjust = 0,
              size = 16 / .pt, colour = "white") +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                       labels = function(x) paste0(100 * x, "%"),
                       expand = c(0, 0)) +
    labs(
      title    = "TP53 binding near CDKN1A in HCT 116",
      subtitle = "ChIP-Atlas records with a reported peak",
      x = NULL, y = NULL
    ) +
    theme_minimal(base_size = 16) +
    theme(
      plot.title.position = "plot",
      plot.title    = element_text(size = 17, face = "bold", colour = "grey10",
                                   margin = margin(b = 2)),
      plot.subtitle = element_text(size = 15, colour = "grey30", margin = margin(b = 6)),
      axis.text.y   = element_text(size = 15, colour = "grey15", hjust = 1),
      axis.text.x   = element_text(size = 14, colour = "grey40"),
      axis.ticks    = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_line(colour = rule, linewidth = 0.25),
      plot.background    = element_rect(fill = "white", colour = NA),
      plot.margin = margin(8, 16, 8, 8)
    )
}

# Claude's scatterplot uses the frozen complete pairs and the reported estimate.
plot_cptac_pairs <- function(data, stats) {
  stopifnot(nrow(data) == stats$pairs)
  ink <- "#1B1B1B"
  ink2 <- "#5A5A5A"
  rule <- "#E6E6E6"
  accent <- "#4A6A8F"
  subtitle <- sprintf("Spearman rho = %.2f   |   %d matched samples",
                      stats$estimate, stats$pairs)

  ggplot2::ggplot(data, ggplot2::aes(x = rna, y = protein)) +
    ggplot2::geom_point(
      shape = 21, size = 2.4, stroke = 0.35,
      fill = accent, colour = "white", alpha = 0.85
    ) +
    ggplot2::labs(
      title    = "CD274 across matched CPTAC samples",
      subtitle = subtitle,
      x        = "CD274 RNA (log2 RPKM)",
      y        = "PD-L1 protein (log2 abundance ratio)"
    ) +
    ggplot2::theme_minimal(base_size = 15) +
    ggplot2::theme(
      plot.background    = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background   = ggplot2::element_rect(fill = "white", colour = NA),
      panel.grid.minor   = ggplot2::element_blank(),
      panel.grid.major   = ggplot2::element_line(colour = rule, linewidth = 0.35),
      axis.line          = ggplot2::element_line(colour = ink, linewidth = 0.4),
      axis.ticks         = ggplot2::element_line(colour = ink, linewidth = 0.4),
      axis.ticks.length  = grid::unit(3, "pt"),
      axis.text          = ggplot2::element_text(colour = ink2, size = 14),
      axis.title         = ggplot2::element_text(colour = ink, size = 14),
      axis.title.x       = ggplot2::element_text(margin = ggplot2::margin(t = 6)),
      axis.title.y       = ggplot2::element_text(margin = ggplot2::margin(r = 6), lineheight = 1.05),
      plot.title         = ggplot2::element_text(colour = ink, size = 17, face = "bold",
                                                 margin = ggplot2::margin(b = 3)),
      plot.subtitle      = ggplot2::element_text(colour = ink2, size = 14,
                                                 margin = ggplot2::margin(b = 8)),
      plot.title.position   = "plot",
      plot.margin        = ggplot2::margin(10, 14, 8, 10)
    )
}
