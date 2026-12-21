# Regenerate the figures and tables from the three offline tutorials.
stopifnot(as.character(utils::packageVersion("genekitr")) == "2.0.0")
output <- "docs/site/examples"

run_example <- function(path, heading) {
  lines <- readLines(path, encoding = "UTF-8")
  start <- match(heading, lines)
  stopifnot(!is.na(start))
  lines <- lines[seq.int(start + 1L, length(lines))]
  opening <- grep("^([`]{3}|~{3})r$", lines)[1L]
  stopifnot(!is.na(opening))
  fence <- substr(lines[opening], 1L, 3L)
  closing <- which(seq_along(lines) > opening & lines == fence)[1L]
  stopifnot(!is.na(closing))
  data <- new.env()
  invisible(capture.output(eval(parse(text = lines[seq.int(opening + 1L, closing - 1L)]), data)))
  data
}

write_table <- function(data, name) {
  row <- function(cells) paste0("| ", paste(cells, collapse = " | "), " |")
  values <- apply(data, 1L, row)
  writeLines(c(row(names(data)), row(rep("---", ncol(data))), values),
             file.path(output, name), useBytes = TRUE)
}

save_figure <- function(plot, stem) {
  ggplot2::ggsave(file.path(output, paste0(stem, ".png")), plot,
                  width = 180, height = 105, units = "mm", dpi = 320, bg = "white")
  ggplot2::ggsave(file.path(output, paste0(stem, ".pdf")), plot,
                  width = 180, height = 105, units = "mm", device = grDevices::cairo_pdf)
}

basic <- run_example("README.md", "## Quick start")
stopifnot(identical(basic$ora$ID, c("Top", "Also")), all(basic$ora$Count == c(3L, 1L)),
          file.exists(file.path(tempdir(), "ora.xlsx")))
write_table(data.frame(
  "Pathway" = basic$ora$Description,
  "Hits" = basic$ora$Count,
  "Adjusted P" = formatC(basic$ora$p.adjust, format = "f", digits = 3),
  check.names = FALSE
), "basic-results.md")
basic_plot <- source(file.path(output, "plot-basic.R"), local = basic)$value
save_figure(basic_plot, "basic-ora")

pro <- run_example("docs/v2/README.md", "### Compare two groups offline")
stopifnot(nrow(pro$fit$results) == 4L, identical(pro$fit$results$overlap, c(2L, 0L, 1L, 1L)))
pro_plot <- source(file.path(output, "plot-comparison.R"), local = pro)$value
save_figure(pro_plot, "pro-comparison")
write_table(data.frame(
  "Group" = pro$fit$results$group,
  "Pathway" = pro$fit$results$term_id,
  "Overlapping genes" = pro$fit$results$overlap,
  "Adjusted P" = formatC(pro$fit$results$p_adjust, format = "f", digits = 3),
  check.names = FALSE
), "pro-results.md")

ids <- run_example("docs/v2/GENE_IDS.md", "## Audit against a local reference")
map <- unique(ids$result$mapping[c("input_id", "gene_id", "status")])
names(map) <- c("Input ID", "Returned gene ID", "Status")
map[["Returned gene ID"]][is.na(map[["Returned gene ID"]])] <- "—"
stopifnot(all(c("ambiguous", "unmatched") %in% map$Status))
write_table(map, "id-results.md")
