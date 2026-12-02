# Run from the checkout with genekitr, svglite and the PBMC example dependencies.
# The PBMC study includes two paired donors in the packaged subset. These
# figures demonstrate pathway displays and preserve the values used to draw them.
source("docs/v2/cell-enrichment-pbmc.R")

output <- commandArgs(trailingOnly = TRUE)
if (length(output) != 1L) stop("Supply one directory for the figure exports.")
dir.create(output, recursive = TRUE, showWarnings = FALSE)

term_names <- data.frame(
  term = c("GO:0034340", "GO:0006955", "GO:0006954"),
  name = c("Response to type I interferon", "Immune response", "Inflammatory response")
)
for (method in c("ora", "gsea")) {
  fit <- get(method)
  fit$inputs$geneset <- list(geneset = gs, geneset_name = term_names)
  p <- plotPathway(fit, font_type = "Arial", main_text_size = 9, legend_text_size = 8)
  stem <- file.path(output, paste0("pbmc-", method))
  ggplot2::ggsave(paste0(stem, ".pdf"), p, width = 170, height = 72,
                  units = "mm", device = grDevices::cairo_pdf, family = "Arial", bg = "white")
  ggplot2::ggsave(paste0(stem, ".svg"), p, width = 170, height = 72,
                  units = "mm", device = svglite::svglite, bg = "white")
  ggplot2::ggsave(paste0(stem, ".png"), p, width = 170, height = 72,
                  units = "mm", dpi = 300, bg = "white")
  ggplot2::ggsave(paste0(stem, ".tiff"), p, width = 170, height = 72,
                  units = "mm", dpi = 600, compression = "lzw", bg = "white")
  write.csv(p$data, paste0(stem, "-source.csv"), row.names = FALSE)
}
