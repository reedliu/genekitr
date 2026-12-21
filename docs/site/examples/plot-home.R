# Figure designs drafted by Claude. Each function draws to the active device.
plot_home_basic <- function(ora) {
  library(ggplot2)
  d <- data.frame(term = as.character(ora$term), fold = as.numeric(ora$fold),
                  hits = as.integer(ora$hits), stringsAsFactors = FALSE)
  n <- nrow(d)
  d$y <- rev(seq_len(n))  # Display the rows in adjusted P order.
  ink <- "#1F2328"
  accent <- "#2E6171"
  xmax <- max(7, ceiling(max(d$fold)) + 1.2)
  p <- ggplot(d) +
    geom_segment(aes(x = 1, xend = 1, y = y - 0.17, yend = y + 0.17),
                 colour = "grey65", linewidth = 0.4) +
    geom_segment(aes(x = 1, xend = fold, y = y, yend = y),
                 colour = accent, linewidth = 1.1, lineend = "round") +
    geom_point(aes(x = fold, y = y), colour = accent, size = 3.2) +
    geom_text(aes(x = fold + 0.18, y = y, label = paste(hits, "genes")),
              hjust = 0, size = 14 / .pt, colour = "grey30") +
    geom_text(aes(x = 0, y = y + 0.42, label = term),
              hjust = 0, vjust = 0.5, size = 14 / .pt, colour = ink) +
    scale_x_continuous(limits = c(0, xmax), breaks = 1:6,
                       labels = function(b) paste0(b, "\u00d7"),
                       expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.6, n + 0.75), expand = c(0, 0)) +
    labs(title = "GO enrichment",
         subtitle = expression(italic("Lingula anatina") ~ "biological processes"),
         x = "Fold enrichment", y = NULL) +
    theme_minimal(base_size = 14) +
    theme(plot.background = element_rect(fill = "white", colour = NA),
          plot.title = element_text(size = 17, face = "bold", colour = ink,
                                    hjust = 0, margin = margin(b = 4)),
          plot.title.position = "plot",
          plot.subtitle = element_text(size = 14, colour = "grey35",
                                       margin = margin(b = 7)),
          axis.text.y = element_blank(),
          axis.ticks.x = element_line(colour = "grey72"),
          axis.text.x = element_text(size = 14, colour = "grey30"),
          axis.title.x = element_text(size = 14, colour = ink,
                                      margin = margin(t = 4)),
          panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(),
          plot.margin = margin(8, 12, 6, 8))
  print(p)
}

plot_home_pro <- function(cohorts) {
  library(ggplot2)
  d <- cohorts
  d$lo <- d$logFC - d$se
  d$hi <- d$logFC + d$se
  d$row <- factor(d$study, levels = rev(d$study))
  d$est <- sprintf("  %.3f \u00b1 %.3f", d$logFC, d$se)
  d$adjusted_p <- ifelse(d$padj < 0.001,
                paste0("  Adj. P ", formatC(d$padj, format = "e", digits = 1)),
                paste0("  Adj. P ", formatC(d$padj, format = "f", digits = 3)))
  ylab <- function(x) paste0(x, "\n", d$pairs[match(x, d$study)], " pairs")
  ink <- "#1F2328"
  accent <- "#2E6171"
  n <- nrow(d)
  p <- ggplot(d, aes(logFC, row)) +
    geom_vline(xintercept = 0, colour = "grey45", linewidth = 0.4) +
    geom_segment(aes(x = lo, xend = hi, yend = row), colour = accent, linewidth = 0.7) +
    geom_point(size = 2.6, colour = accent) +
    geom_text(aes(x = Inf, label = est), hjust = 0, vjust = -0.15,
              size = 14 / .pt, colour = ink, family = "sans") +
    geom_text(aes(x = Inf, label = adjusted_p), hjust = 0, vjust = 1.15,
              size = 14 / .pt, colour = "grey40") +
    annotate("text", x = Inf, y = n + 0.62, label = "  Effect \u00b1 SE",
             hjust = 0, size = 14 / .pt, fontface = "bold", colour = ink) +
    scale_y_discrete(labels = ylab) +
    scale_x_continuous(labels = function(x) sprintf("%.1f", x),
                       expand = expansion(mult = c(0.06, 0.04))) +
    coord_cartesian(clip = "off") +
    labs(title = expression(bolditalic(UAP1L1) ~ bold("in stomach cohorts")),
         subtitle = "Paired tumor and non-tumor tissue",
         x = expression(log[2] ~ "difference (tumor \u2212 non-tumor)"), y = NULL) +
    theme_minimal(base_size = 14) +
    theme(text = element_text(colour = ink),
          plot.title = element_text(size = 17, face = "bold"),
          plot.subtitle = element_text(size = 14, colour = "grey35",
                                       margin = margin(b = 14)),
          plot.title.position = "plot",
          axis.text = element_text(size = 14, colour = ink),
          axis.text.y = element_text(hjust = 0, lineheight = 0.95),
          axis.title.x = element_text(size = 14, margin = margin(t = 6)),
          panel.grid.major.y = element_blank(),
          panel.grid.minor = element_blank(),
          panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.3),
          plot.background = element_rect(fill = "white", colour = NA),
          plot.margin = margin(8, 118, 8, 8))
  print(p)
}
