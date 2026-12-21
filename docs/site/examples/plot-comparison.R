# fit is the compareORA() result from the worked example.
ggplot2::ggplot(fit$results,
                ggplot2::aes(term_id, overlap, fill = group)) +
  ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.72),
                    width = 0.62) +
  ggplot2::geom_text(ggplot2::aes(label = overlap),
                     position = ggplot2::position_dodge(width = 0.72),
                     vjust = -0.45, size = 5) +
  ggplot2::scale_fill_manual(values = c(group_a = "#197667", group_b = "#805c9c"),
                             labels = c(group_a = "Group A", group_b = "Group B")) +
  ggplot2::scale_y_continuous(breaks = 0:2, limits = c(0, 2.35)) +
  ggplot2::labs(x = "Pathway", y = "Overlapping genes", fill = NULL) +
  ggplot2::theme_minimal(base_size = 15) +
  ggplot2::theme(legend.position = "top", panel.grid.major.x = ggplot2::element_blank())
