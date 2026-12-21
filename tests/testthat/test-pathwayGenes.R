test_that("pathway tracing distinguishes input, membership and contribution", {
  de <- data.frame(gene_id = c("A", "B", "C", "D"), group = "RNA",
                   log2fc = c(2, -1, 0.5, -2), p_value = c(.001, .02, .4, .03),
                   p_adjust = c(.01, .1, .6, .1))
  sets <- data.frame(term = c("T1", "T1", "T2"), gene = c("A", "B", "C"))
  fit <- cellEnrich(de, sets, scope = "all_tested", min_gset_size = 1,
                    ora_background = "supplied")
  x <- pathwayGenes(fit, "T1", c("A", "B", "C", "Z"))
  expect_identical(x$in_analysis, c(TRUE, TRUE, TRUE, FALSE))
  expect_identical(x$in_pathway, c(TRUE, TRUE, FALSE, FALSE))
  expect_identical(x$contributes, c(TRUE, FALSE, FALSE, FALSE))
  expect_identical(x$log2fc, c(2, -1, 0.5, NA))
  expect_identical(x$p_value, c(.001, .02, .4, NA))
  expect_equal(x$input_status[4], "absent_from_input")
  expect_error(pathwayGenes(fit, "unknown"), "Choices include.*T1.*fit\\$results\\$term_id")

  legacy <- fit
  legacy$row_audit$log2fc <- NULL
  expect_identical(pathwayGenes(legacy, "T1", "A")$log2fc, 2)
  filtered <- cellEnrich(de, sets, scope = "all_tested", min_gset_size = 2)
  expect_true(is.na(pathwayGenes(filtered, "T2", "C")$contributes))
})

test_that("GSEA scores do not overwrite log fold change", {
  de <- data.frame(gene_id = LETTERS[1:6], group = "RNA", stat = 6:1 - 3.5,
                   log2fc = 60:55, p_adjust = seq_len(6) / 10)
  gs <- data.frame(term = "T1", gene = c("A", "B"))
  fit <- cellEnrich(de, gs, scope = "all_tested", method = "GSEA", min_gset_size = 2)
  x <- gseaPathway(fit, "T1", gene_id = "C", group = "RNA")$genes
  expect_false(x$in_pathway)
  expect_true(x$in_analysis)
  expect_false(x$contributes)
  expect_equal(x$score, 0.5)
  expect_equal(x$log2fc, 58)
  expect_equal(genContext(fit, "C")$rows$p_adjust, 0.3)
  fit$row_audit$log2fc <- NULL
  expect_false("log2fc" %in% names(pathwayGenes(fit, "T1", "C")))
})
