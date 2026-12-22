# Draw the public benchmark figures from checked-in aggregate scores.
output <- "docs/site/examples/benchmarks"
source("docs/site/examples/plot-benchmarks.R")

save_benchmark_figure <- function(draw, stem, height) {
  data <- utils::read.csv(file.path(output, paste0(stem, ".csv")))
  plot <- draw(data)
  ggplot2::ggsave(file.path(output, paste0(stem, ".svg")), plot,
                  width = 600 / 72, height = height / 72, device = svglite::svglite, bg = "white")
  ggplot2::ggsave(file.path(output, paste0(stem, ".pdf")), plot,
                  width = 600 / 72, height = height / 72, device = grDevices::cairo_pdf, bg = "white")
}

save_benchmark_figure(plot_id_challenge, "id-challenge", 295)
save_benchmark_figure(plot_go_recall, "go-display-budget", 325)
save_benchmark_figure(plot_ora_startup, "ora-startup", 375)
