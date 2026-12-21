# Regenerate the figures and tables from the three offline tutorials.
stopifnot(as.character(utils::packageVersion("genekitr")) == "2.0.0")
output <- "docs/site/examples"

run_example <- function(path, heading, data = new.env()) {
  lines <- readLines(path, encoding = "UTF-8")
  start <- match(heading, lines)
  stopifnot(!is.na(start))
  lines <- lines[seq.int(start + 1L, length(lines))]
  opening <- grep("^([`]{3}|~{3})r$", lines)[1L]
  stopifnot(!is.na(opening))
  fence <- substr(lines[opening], 1L, 3L)
  closing <- which(seq_along(lines) > opening & lines == fence)[1L]
  stopifnot(!is.na(closing))
  code <- parse(text = lines[seq.int(opening + 1L, closing - 1L)])
  invisible(capture.output(invisible(eval(code, data))))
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

source(file.path(output, "plot-home.R"), local = TRUE)
save_home_figure <- function(draw, data, stem) {
  svglite::svglite(file.path(output, paste0(stem, ".svg")),
                   width = 440 / 72, height = 300 / 72, bg = "white")
  on.exit(grDevices::dev.off())
  draw(data)
}
save_home_figure(plot_home_basic, read.csv(file.path(output, "home-basic.csv")), "home-basic")
save_home_figure(plot_home_pro, read.csv(file.path(output, "home-pro.csv")), "home-pro")

ids <- run_example("docs/v2/GENE_IDS.md", "## Audit against a local reference")
map <- ids$result$mapping
candidates <- ids$result$candidates
summary <- ids$result$summary
status_labels <- c(matched = "Matched", ambiguous = "Ambiguous",
                   unmatched = "Unmatched", missing_input = "Missing input")
stopifnot(identical(map$input_row_id, seq_len(5L)),
          identical(summary$n_input, c(3L, 1L, 1L, 0L)),
          nrow(candidates) == 7L)

# Status text remains visible for readers who cannot distinguish the colours.
status_badge <- function(status) {
  sprintf('<span class="result-status result-%s">%s</span>',
          status, status_labels[status])
}
map$gene_id[is.na(map$gene_id)] <- "—"
write_table(data.frame(
  "Row" = map$input_row_id,
  "Input ID" = sprintf("`%s`", map$input_id),
  "Returned gene ID" = ifelse(map$gene_id == "—", "—", sprintf("`%s`", map$gene_id)),
  "Status" = status_badge(map$status),
  check.names = FALSE
), "id-results.md")

write_table(data.frame(
  "Input row" = sprintf("%d · `%s`", candidates$input_row_id, candidates$input_id),
  "Candidate gene" = sprintf("`%s`", candidates$candidate_gene_id),
  "Match" = ifelse(candidates$match_type == "exact_symbol", "Exact symbol", "Alias"),
  "Selected" = ifelse(candidates$selected, "Yes", "—"),
  check.names = FALSE
), "id-candidates.md")

tiles <- sprintf(
  '<div class="result-count result-%s"><strong>%d</strong><span>%s</span></div>',
  summary$status, summary$n_input, status_labels[summary$status]
)
writeLines(c("::: {.result-counts}", "", tiles, "", ":::"),
           file.path(output, "id-summary.md"), useBytes = TRUE)

source("docs/site/guide-assets.R", local = TRUE)
