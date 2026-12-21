# Called by example-assets.R after the introductory examples.
guide_output <- file.path(output, "guides")
source(file.path(output, "plot-guides.R"), local = TRUE)

write_guide_plot <- function(plot, stem, width, height) {
  size <- c(width, height) / 72
  ggplot2::ggsave(file.path(guide_output, paste0(stem, ".svg")), plot,
                  width = size[1L], height = size[2L], device = svglite::svglite, bg = "white")
  ggplot2::ggsave(file.path(guide_output, paste0(stem, ".pdf")), plot,
                  width = size[1L], height = size[2L], device = grDevices::cairo_pdf, bg = "white")
}

write_guide_data <- function(data, stem) {
  utils::write.csv(data, file.path(guide_output, paste0(stem, ".csv")), row.names = FALSE)
}

score_guide <- "docs/v2/PATHWAY_SCORES.md"
scored <- run_example(score_guide, "### Run the example")
run_example(score_guide, "### Plot the sample scores", scored)
run_example(score_guide, "## Show within-pair differences", scored)
coverage <- scored$fit$coverage
paired_delta <- scored$fit$scores[, scored$pairs$comparison] -
  scored$fit$scores[, scored$pairs$reference]
stopifnot(identical(coverage$matched, c(8L, 8L, 6L, 1L)),
          identical(coverage$scored, c(TRUE, TRUE, TRUE, FALSE)),
          ncol(scored$fit$scores) == 10L,
          identical(scored$p$data$score, as.vector(scored$fit$scores)),
          identical(scored$paired$data$score, as.vector(paired_delta)))
write_table(data.frame(
  "Pathway" = coverage$pathway,
  "Measured members" = paste(coverage$matched, "of", coverage$members),
  "Scored" = ifelse(coverage$scored, "Yes", "No"),
  check.names = FALSE
), "guides/score-coverage.md")
write_guide_data(scored$p$data, "sample-scores")
write_guide_data(scored$paired$data, "paired-scores")
write_guide_plot(style_pathway_scores(scored$p), "sample-scores", 580, 235)
write_guide_plot(style_pathway_scores(scored$paired, paired = TRUE), "paired-scores", 580, 235)

diagnostics <- "docs/v2/INPUT_DIAGNOSTICS.md"
diagnosed <- run_example(diagnostics, "## GSEA")
run_example(diagnostics, "## ORA", diagnosed)
terms <- diagnosed$ora_qc$term_coverage
stopifnot(all(terms$tested_size == 2L), all(terms$input_overlap == 1L))
write_guide_data(terms, "ora-coverage")
write_guide_plot(plot_ora_coverage(terms), "ora-coverage", 540, 210)

go_guide <- "docs/v2/ENRICHMENT.md"
grouped <- run_example(go_guide, "### See the similarity group")
run_example(go_guide, "### Look up an original term by GO ID", grouped)
run_example(go_guide, "### Search original terms by name", grouped)
run_example(go_guide, "### Compare with protected grouping", grouped)

groups <- grouped$v$groups
term <- as.data.frame(grouped$term)
matches <- as.data.frame(grouped$matches)
protected <- grouped$m
stopifnot(nrow(groups) == 1L, groups$Members == 2L, groups$Separate == 1L,
          term$ID == "GO:0034341", term$representative == "GO:0034340",
          term$relation == "no_is_a_path", term$p.adjust == 0.003,
          term$geneID == "A/B/D", term$extra_hits == "D",
          identical(matches$ID, c("GO:0034340", "GO:0034341")),
          all(protected$ID == protected$representative))

write_table(data.frame(
  "Group" = groups$Group,
  "Representative" = sprintf("%s (`%s`)", groups$GO_name, groups$ID),
  "Adjusted P" = groups$p.adjust,
  "Members" = groups$Members,
  "Separate" = groups$Separate,
  check.names = FALSE
), "guides/viewgo-overview.md")
write_table(data.frame(
  "Field" = c("Original term", "Group", "Representative", "Relation to representative",
              "Adjusted P", "Hits", "Extra hit"),
  "Returned value" = c(sprintf("%s (`%s`)", term$GO_name, term$ID), term$Group,
                       sprintf("%s (`%s`)", groups$GO_name, term$representative),
                       sprintf("`%s`", term$relation), term$p.adjust,
                       gsub("/", ", ", term$geneID, fixed = TRUE), term$extra_hits),
  check.names = FALSE
), "guides/viewgo-id.md")
write_table(data.frame(
  "Original term" = sprintf("%s (`%s`)", matches$GO_name, matches$ID),
  "Relation" = sprintf("`%s`", matches$relation),
  "Adjusted P" = matches$p.adjust,
  check.names = FALSE
), "guides/viewgo-search.md")
write_table(data.frame(
  "Original GO ID" = sprintf("`%s`", protected$ID),
  "Proposed representative" = sprintf("`%s`", protected$proposed_representative),
  "Final representative" = sprintf("`%s`", protected$representative),
  "Decision" = sprintf("`%s`", protected$decision),
  check.names = FALSE
), "guides/viewgo-protected.md")

writeLines(capture.output(print(grouped$v)), file.path(guide_output, "viewgo-overview.txt"))
writeLines(capture.output(print(grouped$term)), file.path(guide_output, "viewgo-id.txt"))
writeLines(capture.output(print(grouped$matches)), file.path(guide_output, "viewgo-search.txt"))

mapping <- attr(grouped$short, "enrich_map")
stopifnot(identical(mapping$representative, c("GO:0034340", "GO:0034340")),
          identical(mapping$extra_hits, c("", "D")))
go_display <- data.frame(
  id = mapping$ID,
  term = c("Type I interferon response", "Type II interferon response"),
  adjusted_p = mapping$p.adjust,
  decision = ifelse(mapping$ID == mapping$representative, "Representative", "Grouped"),
  extra_hits = mapping$extra_hits
)
write_guide_data(go_display, "go-grouping")
write_guide_plot(plot_go_grouping(go_display), "go-grouping", 560, 220)

# Use the checked-in results of the two public queries shown in the guides.
gtex <- utils::read.csv(file.path(guide_output, "tp53-gtex.csv"))
binding <- utils::read.csv(file.path(guide_output, "chip-atlas-tp53.csv"))
write_guide_plot(plot_tissue_expression(gtex), "tp53-gtex", 560, 325)
write_guide_plot(plot_peak_coverage(binding), "chip-atlas-tp53", 540, 215)

cptac <- utils::read.csv(file.path(guide_output, "cptac-cd274.csv"))
cptac_summary <- utils::read.csv(file.path(guide_output, "cptac-cd274-summary.csv"))
stopifnot(nrow(cptac) == cptac_summary$pairs,
          isTRUE(all.equal(stats::cor(cptac$rna, cptac$protein, method = "spearman"),
                           cptac_summary$estimate, tolerance = 1e-12)))
write_guide_plot(plot_cptac_pairs(cptac, cptac_summary), "cptac-cd274", 530, 325)
