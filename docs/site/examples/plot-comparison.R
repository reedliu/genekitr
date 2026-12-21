library(ggplot2)

df <- as.data.frame(fit$results, stringsAsFactors = FALSE)
df <- df[, c("group", "term_id", "overlap")]
df$overlap <- as.numeric(df$overlap)

df$term_id <- factor(df$term_id, levels = c("T1", "T2"))
df$group <- factor(df$group, levels = c("group_a", "group_b"),
                   labels = c("Group A", "Group B"))

y_max <- max(df$overlap)
y_breaks <- seq(0, ceiling(y_max), by = 1)

pal <- c("Group A" = "#176e62", "Group B" = "#775790")
dodge <- position_dodge(width = 0.8)

p <- ggplot(df, aes(x = term_id, y = overlap, fill = group)) +
  geom_col(position = dodge, width = 0.7) +
  geom_text(aes(label = overlap, y = overlap),
            position = dodge, vjust = -0.5, size = 5,
            family = "sans", colour = "black") +
  scale_fill_manual(values = pal, name = NULL) +
  scale_y_continuous(breaks = y_breaks,
                     limits = c(0, ceiling(y_max) + 0.5),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "Term", y = "Overlapping genes") +
  theme_minimal(base_size = 14, base_family = "sans") +
  theme(
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_line(colour = "grey88", linewidth = 0.3),
    axis.line.x = element_line(colour = "black", linewidth = 0.4),
    axis.text = element_text(size = 13, colour = "black"),
    axis.title = element_text(size = 14, colour = "black"),
    legend.text = element_text(size = 13),
    legend.position = "top",
    plot.margin = margin(12, 14, 10, 12)
  )

p
