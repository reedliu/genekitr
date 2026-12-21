plotEvidenceTheme <- function() {
  ggplot2::theme_classic(base_size = 10, base_family = "sans") + ggplot2::theme(
    axis.text = ggplot2::element_text(colour = "#26343F"),
    axis.line = ggplot2::element_line(colour = "#26343F", linewidth = 0.35),
    axis.ticks = ggplot2::element_line(colour = "#26343F", linewidth = 0.3),
    plot.title = ggplot2::element_text(face = "bold", size = 13, colour = "#172633"),
    plot.subtitle = ggplot2::element_text(size = 9, colour = "#486071", margin = ggplot2::margin(b = 8)),
    plot.caption = ggplot2::element_text(hjust = 0, size = 8, colour = "#486071"),
    strip.background = ggplot2::element_rect(fill = "#EDF2F5", colour = NA),
    strip.text = ggplot2::element_text(face = "bold", colour = "#26343F"),
    legend.position = "top", legend.justification = "left",
    plot.margin = ggplot2::margin(9, 12, 8, 10)
  )
}

plotEvidenceShare <- function(x) {
  observed <- x[is.finite(x$fraction), , drop = FALSE]
  unknown <- x[!is.finite(x$fraction), , drop = FALSE]
  ggplot2::ggplot(x, ggplot2::aes(y = .data$label)) +
    ggplot2::geom_blank(ggplot2::aes(x = 0)) +
    ggplot2::geom_segment(data = observed,
      ggplot2::aes(x = 0, xend = .data$fraction, yend = .data$label),
      colour = "#AFC4D0", linewidth = 0.65) +
    ggplot2::geom_point(data = observed, ggplot2::aes(x = .data$fraction),
                        colour = "#1B6683", size = 3) +
    ggplot2::geom_text(data = unknown, ggplot2::aes(x = 0, label = .data$status_label),
                       hjust = 0, colour = "#526C7C", size = 2.8) +
    ggplot2::scale_x_continuous(labels = function(x) paste0(format(100 * x, trim = TRUE), "%"),
                               expand = ggplot2::expansion(mult = c(0.03, 0.10))) +
    ggplot2::labs(y = NULL) + plotEvidenceTheme() +
    ggplot2::theme(axis.ticks.y = ggplot2::element_blank())
}
