test_that("cell enrichment audits ambiguous IDs and collisions within groups", {
  ref <- data.frame(gene_id = letters[1:6], symbol = LETTERS[1:6],
                    alias = c("OLD_A", "SHARED", "SHARED", "", "", ""))
  de <- data.frame(id = c("A", "OLD_A", "B", "SHARED", "D", "F", "UNKNOWN",
                          "OLD_A", "B", "D", "E", NA),
                   cell = rep(c("NK", "T"), c(7, 5)),
                   effect = c(2, 1, 1, 3, 0, 0, 1, 1, 0, 0, 2, 3),
                   fdr = c(.001, .03, .01, .001, .6, .7, .02, .03, .5, .6, .01, .001))
  gs <- data.frame(term = c("signal", "signal", "other", "other"),
                   gene = c("a", "b", "d", "e"))

  x <- cellEnrich(de, gs, scope = "all_tested", gene_col = "id",
                      group_col = "cell", effect_col = "effect", p_adjust_col = "fdr",
                      id_reference = ref, id_metadata = list(release = "frozen-1"),
                      min_gset_size = 1, reference = "NK")
  expect_identical(x$row_audit$input_row_id, seq_len(nrow(de)))
  expect_identical(x$row_audit$input_id, de$id)
  expect_identical(x$row_audit$status[c(1, 2, 4, 7, 8, 12)],
                   c("duplicate_gene", "duplicate_gene", "ambiguous", "unmatched",
                     "selected", "missing_input"))
  expect_identical(x$mapping$metadata$release, "frozen-1")
  expect_identical(x$inputs$universe$NK, c("b", "d", "f"))
  expect_identical(x$background$NK, c("b", "d"))
  expect_false(x$row_audit$in_effective_background[6])
  expect_identical(x$drivers$input_row_id, c(3L, 8L, 11L))
  expect_identical(x$drivers$input_id, de$id[x$drivers$input_row_id])
  expect_identical(x$drivers$effect, de$effect[x$drivers$input_row_id])
  expect_identical(x$metadata$cell_enrichment$inference, "descriptive")
  expect_equal(subset(x$comparison, term_id == "signal")$shared_genes, 0)
  expect_identical(genContext(x, "a")$coverage$in_effective_background, c(FALSE, TRUE))
  context <- genContext(x, "c")
  expect_identical(context$coverage$status, c("unresolved_candidate", "absent_from_input"))
  expect_identical(context$candidates$input_row_id, 4L)
  expect_equal(nrow(context$pathways), 0L)
  expect_error(cellEnrich(de, gs, scope = "significant_only"), "complete external DE table")
  expect_error(cellEnrich(de, gs), "complete external DE table")
})

test_that("cell GSEA links leading-edge genes back to the correct group and input rows", {
  skip_if_not_installed("fgsea")
  skip_if_not_installed("BiocParallel")
  genes <- letters[1:8]
  de <- data.frame(gene_id = rep(genes, 2), group = rep(c("NK", "T"), each = 8),
                   stat = c(8, 7, 6, 5, -1, -2, -3, -4, -8, -7, -6, -5, 1, 2, 3, 4))
  gs <- data.frame(term = rep(c("signal", "full"), c(4, 8)), gene = c(genes[1:4], genes))
  x <- cellEnrich(de, gs, scope = "all_tested", method = "GSEA",
                      min_gset_size = 2)
  i <- x$drivers$input_row_id
  expect_true(length(i) > 0L)
  expect_identical(x$drivers$group, de$group[i])
  expect_identical(x$drivers$score, de$stat[i])
  expect_identical(x$drivers$gene_id, de$gene_id[i])
  expect_true(all(x$row_audit$in_effective_background))
  expect_true(all(x$row_audit$mapping_status == "as_supplied"))
  expect_equal(subset(x$results, term_id == "full")$status, rep("covers_ranking", 2))
  expect_equal(nrow(genContext(x, "a")$pathways), 2L)
})

test_that("cell enrichment exports row evidence and preserves empty groups", {
  de <- data.frame(gene_id = c(" A ", "B", NA), group = c("NK", "NK", "T"),
                   log2fc = c(1, 0, 2), p_adjust = c(.01, .6, .01))
  gs <- data.frame(term = "signal", gene = "A")
  x <- cellEnrich(de, gs, scope = "all_tested", min_gset_size = 1)
  expect_identical(x$inputs$universe$T, character())
  expect_identical(x$drivers$input_id, " A ")
  expect_equal(length(x$background$T), 0L)
  expect_true(is.na(subset(x$results, group == "T")$p_adjust))
  expect_identical(genContext(x, "A")$coverage$status, c("observed", "absent_from_input"))
  skip_if_not("package:genekitr" %in% search())
  target <- tempfile()
  on.exit(unlink(target, recursive = TRUE))
  expect_invisible(exportEnrich(x, target))
  expect_true(all(file.exists(file.path(target, c("row_audit.tsv", "drivers.tsv",
                                                   "id-mapping.tsv", "replay.R")))))
  archived <- readRDS(file.path(target, "analysis.rds"))
  expect_identical(archived$fit$row_audit, x$row_audit)
  expect_identical(archived$mapping, x$mapping)
})
