# Published benchmark figures drafted by Claude.
library(ggplot2)

# Correct mappings and their denominators come from the archived challenge.
plot_id_challenge <- function(data) {
  d <- data
  tools <- names(sort(tapply(d$correct, d$tool, mean)))
  d$species <- factor(d$species, levels = c("Human", "Mouse"))
  d$y <- match(d$tool, tools) + ifelse(d$species == "Human", 0.16, -0.16)
  ref <- unique(d$reference_n)
  stopifnot(length(ref) == 1L)
  breaks <- seq(0, ref, length.out = 5)
  lab_x <- ref * 1.025
  wrap <- function(x) vapply(strwrap(x, width = 20, simplify = FALSE),
                            paste, character(1), collapse = "\n")
  ggplot(d, aes(y = y, colour = species, shape = species)) +
    geom_vline(xintercept = ref, linetype = "22", linewidth = 0.3, colour = "grey55") +
    geom_segment(aes(x = 0, xend = correct, yend = y), linewidth = 0.8, lineend = "butt") +
    geom_point(aes(x = correct), size = 3.4) +
    geom_text(aes(x = lab_x, label = correct),
              hjust = 0, size = 15 / .pt, fontface = "bold", show.legend = FALSE) +
    scale_x_continuous(limits = c(0, ref * 1.12), breaks = breaks,
                       expand = expansion(mult = c(0, 0))) +
    scale_y_continuous(breaks = seq_along(tools), labels = wrap(tools),
                       expand = expansion(add = 0.45)) +
    scale_colour_manual(values = c(Human = "#276780", Mouse = "#995131"), name = NULL) +
    scale_shape_manual(values = c(Human = 16, Mouse = 17), name = NULL) +
    coord_cartesian(clip = "off") +
    labs(title = "Mapping to the reference Entrez ID",
         x = paste("Correct mappings out of", ref), y = NULL) +
    theme_classic(base_size = 16) +
    theme(
      plot.title.position   = "plot",
      plot.title    = element_text(size = 18, face = "bold", colour = "grey10"),
      axis.text.y   = element_text(size = 16, colour = "grey15", lineheight = 0.9),
      axis.text.x   = element_text(size = 15, colour = "grey30"),
      axis.title.x  = element_text(size = 16, colour = "grey20", margin = margin(t = 4)),
      axis.line.y   = element_blank(),
      axis.ticks.y  = element_blank(),
      axis.line.x   = element_line(linewidth = 0.3, colour = "grey40"),
      axis.ticks.x  = element_line(linewidth = 0.3, colour = "grey40"),
      panel.grid.major.x = element_line(linewidth = 0.25, colour = "grey90"),
      legend.position      = "top",
      legend.justification = "left",
      legend.direction     = "horizontal",
      legend.text          = element_text(size = 16),
      legend.key.width     = unit(14, "pt"),
      legend.margin        = margin(0, 0, 0, 0),
      legend.box.spacing   = unit(2, "pt"),
      plot.margin          = margin(8, 22, 6, 8)
    )
}

plot_go_recall <- function(data) {
  stopifnot(all(c("name", "recall_pct") %in% names(data)),
            is.numeric(data$recall_pct))

  highlight <- "Genekitr"
  df <- data.frame(
    name       = as.character(data$name),
    recall_pct = data$recall_pct,
    stringsAsFactors = FALSE
  )
  df$is_hl <- df$name == highlight
  df$label <- sprintf("%.2f%%", df$recall_pct)
  df$name  <- factor(df$name, levels = df$name[order(df$recall_pct)])

  ggplot(df, aes(x = recall_pct, y = name)) +
    geom_col(aes(fill = is_hl), width = 0.62) +
    geom_text(aes(label = label, fontface = ifelse(is_hl, "bold", "plain")),
              hjust = -0.2, size = 15 / .pt, colour = "#1A1A1A") +
    scale_fill_manual(values = c(`TRUE` = "#0B4F8A", `FALSE` = "#9A9A9A"),
                      guide = "none") +
    scale_x_continuous(limits = c(0, 40), breaks = seq(0, 40, 10),
                       expand = expansion(mult = c(0, 0.01)),
                       labels = function(x) paste0(x, "%")) +
    scale_y_discrete(labels = function(x) vapply(strwrap(x, width = 22, simplify = FALSE),
                                                    paste, character(1), collapse = "\n")) +
    labs(
      title = "Held-out genes recovered",
      x = "Mean recall across 34 signatures", y = NULL
    ) +
    theme_minimal(base_size = 16) +
    theme(
      plot.background    = element_rect(fill = "white", colour = NA),
      panel.background   = element_rect(fill = "white", colour = NA),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_line(colour = "#E3E3E3", linewidth = 0.3),
      axis.text.y        = element_text(colour = "#1A1A1A", size = 16),
      axis.text.x        = element_text(colour = "#4D4D4D", size = 10),
      axis.title.x       = element_text(colour = "#333333", size = 16,
                                        margin = margin(t = 6)),
      axis.line.x        = element_line(colour = "#333333", linewidth = 0.4),
      plot.title         = element_text(face = "bold", size = 18, colour = "#111111"),
      plot.title.position = "plot",
      plot.margin        = margin(10, 16, 8, 10)
    )
}

# Paired-dot design by Claude, drawn directly from release and comparator medians.
plot_ora_startup <- function(data) {
  tools <- c("Genekitr 2.0.0", "clusterProfiler 4.22.1")
  panel <- function(release, enricher, title, unit) {
    studies <- factor(data$label, levels = rev(data$label))
    points <- data.frame(
      study = rep(studies, 2L),
      tool = factor(rep(tools, each = nrow(data)), levels = tools),
      time = c(release, enricher)
    )
    breaks <- pretty(c(0, points$time), n = 4L)
    ggplot(points, aes(x = time, y = study)) +
      geom_segment(
        data = data.frame(study = studies, release, enricher),
        aes(x = release, xend = enricher, y = study, yend = study),
        inherit.aes = FALSE, colour = "grey76", linewidth = 0.75
      ) +
      geom_point(aes(colour = tool, shape = tool), size = 3.8) +
      scale_colour_manual(values = c("#1B5E66", "#B4553A"), name = NULL) +
      scale_shape_manual(values = c(16, 15), name = NULL) +
      scale_x_continuous(breaks = breaks, limits = c(0, max(breaks)),
                         expand = expansion(mult = c(0, .04))) +
      scale_y_discrete(expand = expansion(add = .55)) +
      labs(title = title, x = unit, y = NULL) +
      theme_minimal(base_size = 16) +
      theme(panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
            panel.grid.major.x = element_line(colour = "grey89", linewidth = .35),
            axis.line.y = element_line(colour = "grey35", linewidth = .4),
            axis.text.y = element_text(colour = "grey15"),
            plot.title = element_text(face = "bold", size = 17, margin = margin(b = 7)),
            plot.title.position = "plot")
  }
  total <- panel(data$release_total_ms / 1000, data$enricher_total_ms / 1000,
                 "From package loading to first ORA result", "Elapsed time (seconds)")
  first <- panel(data$release_first_ms, data$enricher_first_ms,
                 "First call after package loading", "Elapsed time (milliseconds)")
  patchwork::wrap_plots(total, first, ncol = 1, guides = "collect") &
    theme(legend.position = "top", legend.justification = "left",
          legend.text = element_text(size = 15))
}
