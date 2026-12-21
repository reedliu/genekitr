test_that("fgsea import preserves statistics and requires original curve inputs", {
  raw <- data.frame(pathway = "T1", ES = .7, NES = 1.4, pval = .02, padj = .04, size = 2L)
  raw$leadingEdge <- list(c("A", "B"))
  ranks <- c(A = 3, B = 2, C = -1, D = -2)
  sets <- list(T1 = c("A", "B", "E"))
  x <- importFGSEA(raw, ranks, sets)
  expect_identical(x$source_result, raw)
  expect_identical(x$gsea_df$p.adjust, raw$padj)
  expect_equal(pathwayGenes(x, "T1", "E")$in_analysis, FALSE)
  expect_error(plotGSEA(importFGSEA(raw), plot_type = "fgsea"), "original ranks")
  expect_error(importFGSEA(raw, ranks, list(T1 = c("A", "C"))), "differ")
  expect_error(importFGSEA(raw, ranks), "both")
})

test_that("g:Profiler import preserves adjusted values and effective domain", {
  raw <- data.frame(term_id = "GO:1", term_name = "A process", source = "GO:BP",
                    p_value = .02, intersection_size = 2L, query_size = 10L,
                    term_size = 4L, effective_domain_size = 100L, intersection = "A,B")
  x <- importGProfiler(list(result = raw, meta = list(
    version = "test", query_metadata = list(significance_threshold_method = "g_SCS"))))
  expect_identical(x$p.adjust, raw$p_value)
  expect_false("pvalue" %in% names(x))
  expect_equal(x$FoldEnrich, 5)
  expect_identical(x$geneID, "A/B")
  expect_equal(attr(x, "enrichment_provenance")$correction, "g_SCS")
  expect_error(importGProfiler(raw[, -4]), "p_value")
})
