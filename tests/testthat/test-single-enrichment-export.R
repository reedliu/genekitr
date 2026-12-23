singleExportCollection <- function() {
  list(geneset = data.frame(term = rep(c("Top", "Bottom"), each = 5L),
                            gene = letters[c(1:5, 16:20)]),
       geneset_name = data.frame(term = c("Top", "Bottom"), name = c("Top", "Bottom")),
       organism = "custom", type = "custom")
}

test_that("single ORA distinguishes no background hits, size limits and reporting filters", {
  sets <- singleExportCollection()
  hits <- letters[1:3]
  no_match <- expect_error(genORA("outside", sets, min_gset_size = 2L),
                           "effective background", class = "genekitr_empty_enrichment")
  expect_identical(no_match$diagnostics$status, "no_ids_in_background")
  expect_error(genORA(hits, sets, min_gset_size = 6L), "size limits",
               class = "genekitr_empty_enrichment")
  empty <- genORA(hits, sets, min_gset_size = 2L, p_cutoff = 0, on_empty = "return")
  expect_equal(nrow(empty), 0L)
  qc <- attr(empty, "enrichment_diagnostics")
  expect_identical(qc$status, "p_filtered")
  expect_equal(qc$tested_sets, 1L)
  expect_equal(qc$background_genes, 10L)
  groups <- genORA(c(hits, "outside"), sets, group_list = c(rep("A", 3L), "B"),
                   p_cutoff = 1, q_cutoff = 1, min_gset_size = 2L)
  expect_identical(groups$Cluster, "A")
  expect_identical(attr(groups, "enrichment_diagnostics")$status,
                   c("reported", "no_ids_in_background"))
})

test_that("single-run exports replay their analysis from saved inputs", {
  sets <- singleExportCollection()
  ranks <- stats::setNames(c(10:1, -1:-10), letters[1:20])
  ora <- genORA(names(ranks)[1:3], sets, p_cutoff = 1, q_cutoff = 1,
                min_gset_size = 2L, universe = letters)
  expect_error(exportEnrich(ora[FALSE, ], tempfile()), "original analysis result")
  for (fixed_seed in c(TRUE, FALSE)) {
    set.seed(81L)
    seed <- .Random.seed
    gsea <- genGSEA(ranks, sets, min_gset_size = 2L, p_cutoff = 1, q_cutoff = NULL,
                    set_seed = fixed_seed)
    expect_gt(nrow(gsea$gsea_df), 0L)
    expect_identical(identical(seed, .Random.seed), fixed_seed)
    state_after_fit <- .Random.seed
    export_dir <- tempfile()
    exportEnrich(gsea, export_dir)
    saved <- readRDS(file.path(export_dir, "analysis.rds"))
    expect_identical(saved$fit, gsea)
    expect_true(file.exists(file.path(export_dir, "ranking.tsv")))
    expect_invisible(replaySingleEnrichment(saved$fit, saved$method))
    expect_identical(.Random.seed, state_after_fit)
    unlink(export_dir, recursive = TRUE)
  }
  export_dir <- tempfile()
  exportEnrich(ora, export_dir)
  on.exit(unlink(export_dir, recursive = TRUE), add = TRUE)
  saved <- readRDS(file.path(export_dir, "analysis.rds"))
  expect_true(all(file.exists(file.path(export_dir, c("background.tsv", "mapping.tsv",
                                                     "pathway_membership.tsv", "diagnostics.tsv")))))
  expect_invisible(replaySingleEnrichment(saved$fit, saved$method))
})

test_that("empty GSEA results preserve the cause and can be exported", {
  sets <- singleExportCollection()
  ranks <- stats::setNames(c(10:1, -1:-10), letters[1:20])
  expect_error(genGSEA(stats::setNames(ranks, paste0("unknown", seq_along(ranks))),
                       sets, min_gset_size = 2L), "No ranking IDs", class = "genekitr_empty_enrichment")
  expect_error(genGSEA(replace(ranks, TRUE, 1), sets, min_gset_size = 2L),
               "two distinct scores", class = "genekitr_empty_enrichment")
  expect_error(genGSEA(ranks, sets, min_gset_size = 6L), "size limits",
               class = "genekitr_empty_enrichment")
  fit <- genGSEA(ranks, sets, min_gset_size = 2L, p_cutoff = 1, q_cutoff = 0,
                 set_seed = TRUE, on_empty = "return")
  expect_equal(nrow(fit$gsea_df), 0L)
  expect_identical(attr(fit, "enrichment_diagnostics")$status, "q_filtered")
  expect_gt(attr(fit, "enrichment_diagnostics")$tested_sets, 0L)
  target <- tempfile()
  exportEnrich(fit, target)
  on.exit(unlink(target, recursive = TRUE), add = TRUE)
  expect_invisible(replaySingleEnrichment(fit, "genGSEA"))
})
