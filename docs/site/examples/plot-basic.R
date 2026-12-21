plotEnrich(ora, plot_type = "dot", scale_ratio = 6,
           up_color = "#176e62", down_color = "#77718d") +
  ggplot2::labs(y = NULL, color = "Adjusted P", size = "Hits") +
  ggplot2::theme_minimal(base_size = 15)
