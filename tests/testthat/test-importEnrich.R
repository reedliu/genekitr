test_that("Enrichr and g:Profiler preserve distinct enrichment metrics", {
  skip_if_not("package:genekitr" %in% search())
  enr <- data.frame(Term = "Immune response", Overlap = "12/82",
                    `Adjusted P-value` = .003, `Odds Ratio` = 10,
                    Genes = "A; B", check.names = FALSE)
  result <- importEnrich(enr)
  expect_equal(result$RichFactor, 12 / 82)
  expect_equal(result$Count, 12)
  expect_null(result$FoldEnrich)
  expect_identical(result$geneID, "A/B")
  expect_equal(result$p.adjust, .003)
  expect_s3_class(plotEnrich(result, plot_type = "dot"), "ggplot")
  expect_error(plotEnrich(result, term_metric = "FoldEnrich"), "FoldEnrich not included")

  gost <- data.frame(native = c("GO:1", "GO:2"), term_name = c("Immune response", "DNA repair"),
                     query = c("Group 1", "Group 2"), p_value = c(.01, .3),
                     intersection_size = c(4, 6), term_size = c(20, 25))
  result <- importEnrich(list(result = gost, meta = list()))
  expect_equal(result$p.adjust, gost$p_value)
  expect_null(result$pvalue)
  expect_identical(result$query, gost$query)
  expect_equal(result$RichFactor, c(.2, .24))
  p <- plotPathway(result)
  expect_equal(sum(p$data$status == "not_reported"), 2)
  expect_true(all(is.na(p$data$score[p$data$status == "not_reported"])))
  expect_equal(sum(p$data$significant, na.rm = TRUE), 1)
})

test_that("GSEA summary imports preserve signed NES and the available FDR", {
  skip_if_not("package:genekitr" %in% search())
  fgsea <- data.frame(pathway = c("Set A", "Set B"), NES = c(-1.7, 1.2),
                      pval = c(.01, .2), padj = c(.02, .2), size = c(10, 12))
  fgsea$leadingEdge <- list(c("A", "B"), "C")
  result <- importEnrich(fgsea)
  expect_identical(result$NES, fgsea$NES)
  expect_identical(result$core_enriched_geneID, c("A/B", "C"))
  expect_identical(result$core_enriched_count, c(2L, 1L))

  file <- tempfile(fileext = ".xls")
  on.exit(unlink(file), add = TRUE)
  writeLines(c("NAME\tSIZE\tNES\tNOM p-val\tFDR q-val",
               "Set A\t10\t-1.7\t0\t0.04"), file)
  result <- importEnrich(file)
  expect_identical(result$NES, -1.7)
  expect_identical(result$pvalue, 0)
  expect_identical(result$qvalue, .04)
  expect_null(result$p.adjust)
  expect_null(result$core_enriched_geneID)
  expect_s3_class(plotPathway(result), "ggplot")
})

test_that("PANTHER reads the named reference and analyzed populations", {
  skip_if_not("package:genekitr" %in% search())
  file <- tempfile(fileext = ".txt")
  on.exit(unlink(file), add = TRUE)
  writeLines(c("PANTHER Overrepresentation Test",
               paste("GO biological process complete", "Homo sapiens - REFLIST (21000)",
                     "input (100)", "input (expected)", "input (over/under)",
                     "input (fold Enrichment)", "input (raw P-value)", "input (FDR)",
                     sep = "\t"),
               "Immune response (GO:0006955)\t100\t5\t0.48\t+\t10.5\t0.002\t0.02"),
             file)
  result <- importEnrich(file)
  expect_identical(result$ID, "GO:0006955")
  expect_equal(result$RichFactor, .05)
  expect_equal(result$GeneRatio, .05)
  expect_equal(result$BgRatio, 100/21000)
  expect_equal(result$FoldEnrich, 10.5)
  expect_equal(result$qvalue, .02)
  expect_s3_class(plotEnrich(result, plot_type = "bar"), "ggplot")
})

test_that("clusterProfiler and ShinyGO results enter the same plotting workflow", {
  skip_if_not("package:genekitr" %in% search())
  skip_if_not_installed("clusterProfiler")
  gs <- data.frame(term = rep(c("term-a", "term-b"), each = 3), gene = letters[1:6])
  native <- clusterProfiler::enricher(c("a", "b", "d"), TERM2GENE = gs,
                                      minGSSize = 1, pvalueCutoff = 1, qvalueCutoff = 1)
  result <- importEnrich(native)
  expect_identical(result$ID, as.data.frame(native)$ID)
  expect_equal(result$FoldEnrich, result$GeneRatio / result$BgRatio)
  expect_s3_class(plotEnrich(result, plot_type = "dot"), "ggplot")

  shiny <- data.frame(`Ontology Code` = "GO:1", Pathway = "Immune response",
                      nGenes = 4, `Pathway Genes` = 20, `Enrichment FDR` = .02,
                      Genes = "A B C D", `Fold Enrichment` = 3, check.names = FALSE)
  result <- importEnrich(shiny)
  expect_equal(result$RichFactor, .2)
  expect_equal(result$qvalue, .02)
  expect_identical(result$geneID, "A/B/C/D")
})

test_that("pathway plots distinguish tested zero overlap from an unavailable result", {
  skip_if_not("package:genekitr" %in% search())
  gs <- data.frame(term = c("signal", "other", "outside"), gene = c("A", "B", "C"))
  fit <- compareORA(list(T = "A", B = character()), c("A", "B"), gs, min_gset_size = 1)
  p <- plotPathway(fit, terms = c("signal", "other", "outside"))
  tested_zero <- subset(p$data, group == "T" & term_id == "other")
  expect_identical(tested_zero$status, "tested")
  expect_equal(tested_zero$score, 0)
  expect_true(is.na(subset(p$data, group == "B" & term_id == "signal")$score))
  expect_true(is.na(subset(p$data, group == "T" & term_id == "outside")$score))
  expect_equal(nrow(ggplot2::ggplot_build(p)$data[[1L]]), 6)
})
