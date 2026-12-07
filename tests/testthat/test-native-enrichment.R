enrichmentCollection <- function(pathways) {
  ids <- names(pathways)
  list(geneset = data.frame(term = rep(ids, lengths(pathways)),
                           gene = unlist(pathways, use.names = FALSE)),
       geneset_name = data.frame(term = ids, name = tolower(ids)),
       organism = "custom", type = "custom")
}

test_that("genORA preserves the annotated background and hit-based adjustment family", {
  pathways <- list(Top = letters[1:4], Also = letters[3:6], Zero = letters[7:10],
                   Tiny = "a")
  sets <- enrichmentCollection(pathways)
  genes <- c("a", "b", "c", "outside")
  result <- genORA(genes, sets, universe = c(letters[1:10], "unannotated"),
                   min_gset_size = 2L, p_cutoff = 1, q_cutoff = 1)
  expected <- stats::phyper(c(2, 0), 4, 6, 3, lower.tail = FALSE)
  expect_identical(result$ID, c("Top", "Also"))
  expect_equal(result$Count, c(3L, 1L))
  expect_equal(result$pvalue, expected)
  expect_equal(result$p.adjust, stats::p.adjust(expected, "BH"))
  expect_equal(result$GeneRatio, c(1, 1 / 3))
  expect_equal(result$geneID, c("a/b/c", "c"))
  expect_identical(attr(result, "enrichment_provenance")$engine, "stats")
  expect_error(genORA("outside", sets), "No terms enriched")
})

test_that("genGSEA retains direct engine statistics and redraws from saved results", {
  genes <- letters[1:20]
  ranks <- stats::setNames(c(10:1, -1:-10), genes)
  pathways <- list(Bottom = tail(genes, 5L), Center = genes[8:13], Top = genes[1:5])
  sets <- enrichmentCollection(pathways)
  set.seed(1L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  direct <- as.data.frame(fgsea::fgseaMultilevel(pathways, ranks, minSize = 2L, eps = 1e-10,
                                                BPPARAM = BiocParallel::SerialParam()))
  set.seed(79L)
  state <- .Random.seed
  fit <- genGSEA(ranks, sets, min_gset_size = 2L, p_cutoff = 1, q_cutoff = 1,
                 set_seed = TRUE)
  expect_identical(.Random.seed, state)
  stat <- attr(fit, "gsea_statistics")
  expect_identical(stat, direct[names(stat)])
  table <- fit$gsea_df
  index <- match(table$ID, direct$pathway)
  expect_true(all(mapply(setequal, strsplit(table$core_enriched_geneID, "/", fixed = TRUE),
                         direct$leadingEdge[index])))
  expect_identical(attr(fit, "enrichment_provenance")$engine, "fgsea")

  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit({grDevices::dev.off(); unlink(file)}, add = TRUE)
  expect_s3_class(invisible(plotGSEA(fit, plot_type = "fgsea", show_pathway = "Top")), "ggplot")
  expect_identical(.Random.seed, state)
  attr(fit, "gsea_statistics") <- NULL
  expect_s3_class(invisible(plotGSEA(fit, plot_type = "fgsea", show_pathway = table$ID[1L])),
                  "ggplot")
  expect_identical(.Random.seed, state)
})
