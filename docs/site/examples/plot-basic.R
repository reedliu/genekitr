library(ggplot2)

plot_df <- ora
plot_df$Description <- factor(plot_df$Description, levels = rev(unique(ora$Description)))

count_breaks <- sort(unique(plot_df$Count))
p_breaks <- c(0.2, 0.4, 0.6, 0.8)

p <- ggplot(plot_df, aes(x = FoldEnrich, y = Description)) +
  geom_vline(xintercept = 1, colour = "grey55", linewidth = 0.3, linetype = "dashed") +
  geom_point(aes(size = Count, fill = p.adjust), shape = 21, colour = "#0d3f38", stroke = 0.8) +
  scale_x_continuous(limits = c(0, 3), breaks = 0:3, expand = expansion(mult = c(0.02, 0.04))) +
  scale_y_discrete(expand = expansion(add = 0.7)) +
  scale_size_continuous(range = c(6, 12), breaks = count_breaks,
                        labels = function(x) format(x, scientific = FALSE, trim = TRUE),
                        name = "Overlapping genes") +
  scale_fill_gradient(low = "#176e62", high = "#d4ebe6",
                      limits = range(plot_df$p.adjust),
                      breaks = p_breaks,
                      labels = function(x) format(x, scientific = FALSE, trim = TRUE, nsmall = 1),
                      name = "Adjusted P") +
  guides(size = guide_legend(order = 1, override.aes = list(fill = "grey80", colour = "#0d3f38")),
         fill = guide_colourbar(order = 2, barheight = grid::unit(28, "mm"), barwidth = grid::unit(4, "mm"),
                                ticks.colour = "white", display = "rectangles")) +
  labs(x = "Fold enrichment", y = NULL) +
  theme_minimal(base_size = 14, base_family = "sans") +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey90", linewidth = 0.3),
    axis.text = element_text(colour = "black", size = 13),
    axis.title.x = element_text(size = 14, margin = margin(t = 8)),
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 12),
    plot.margin = margin(10, 12, 10, 10)
  )

p
