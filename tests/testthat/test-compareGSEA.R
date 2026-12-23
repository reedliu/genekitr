test_that("GSEA preparation keeps all eligible scores, preserves ties and audits exclusions", {
  de <- data.frame(gene_id = c("c", "a", "b", "d", NA, "b", "e", "f"),
                   group = c(rep("NK", 5), rep("T", 3)),
                   score = c(-1, 2, 2, NA, 4, 0, Inf, 1),
                   keep = c(TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, TRUE, NA))
  prepared <- prepareGSEA(de, "score", eligible_col = "keep", ranked_scope = "all_tested")
  expect_identical(prepared$rankings, list(NK = c(a = 2, b = 2, c = -1), T = c(b = 0)))
  expect_identical(prepared$audit$rank, c(3L, 1L, 2L, NA, NA, 1L, NA, NA))
  expect_identical(which(prepared$audit$tied_score), c(2L, 3L))
  expect_identical(prepared$audit$status[c(4, 5, 7, 8)],
                   c("unavailable_score", "missing_gene", "unavailable_score", "unknown_eligibility"))
  expect_error(prepareGSEA(rbind(de, de[1, ]), "score"), "Duplicate mapped gene 'c'")
})

test_that("grouped GSEA preserves failed states and compares exact leading-edge IDs", {
  skip_if_not_installed("fgsea")
  skip_if_not_installed("BiocParallel")
  genes <- letters[1:8]
  de <- data.frame(gene_id = rep(genes, 2), group = rep(c("NK", "T"), each = 8),
                   stat = c(8, 7, 6, 5, -1, -2, -3, -4, -8, -7, -6, -5, 1, 2, 3, 4))
  gs <- data.frame(term = c(rep("top", 4), rep("bottom", 4), rep("all", 8), "small"),
                   gene = c(genes, genes, "z"))
  prepared <- prepareGSEA(de, "stat", ranked_scope = "all_tested")
  prepared$rankings$invalid <- c(a = 1, b = 2)
  set.seed(371L)
  state <- .Random.seed
  fit <- compareGSEA(prepared, gs, min_gset_size = 2, reference = "NK")
  expect_identical(.Random.seed, state)
  expect_identical(fit$metadata$ranked_scope, "all_tested")
  expect_identical(fit$results$status[fit$results$group == "NK"],
                   c("tested", "tested", "covers_ranking", "outside_size"))
  expect_true(all(fit$results$status[fit$results$group == "invalid"] == "invalid_ranking"))
  matrix <- plotGSEACompare(fit, terms = c("top", "all"), groups = c("invalid", "NK", "T"))
  expect_identical(levels(matrix$data$group), c("invalid", "NK", "T"))
  expect_true(all(is.na(matrix$data$fill_nes[matrix$data$status != "tested"])))
  expect_equal(matrix$data$fill_nes[matrix$data$status == "tested"],
               matrix$data$NES[matrix$data$status == "tested"])
  edge <- plotGSEACompare(fit, "top", groups = c("invalid", "NK", "T"),
                          type = "leading_edge", genes = "a")
  expect_identical(as.character(edge$data$membership),
                   c("Test unavailable", "Leading edge", "Leading edge"))
  top <- subset(fit$comparison, group == "T" & term_id == "top")
  expect_false(top$same_direction)
  expect_equal(top$jaccard, 1)
  expect_setequal(subset(fit$edge_comparison, term_id == "top")$gene_id, genes[1:4])
  expect_identical(do.call(compareGSEA, fit$inputs)$results, fit$results)
  args <- utils::modifyList(fit$inputs, list(adjust_scope = "all_groups"))
  all <- do.call(compareGSEA, args)$results
  tested <- all$status == "tested"
  expect_equal(all$p_adjust[tested], stats::p.adjust(all$p_value[tested], "BH"))
})

test_that("GSEA walkthrough exposes exclusions and matches the direct engine", {
  skip_if_not_installed("fgsea")
  skip_if_not_installed("BiocParallel")
  ranks <- list(NK = stats::setNames(c(8, 7, 6, 5, -1, -2, -3, -4), letters[1:8]),
                T = stats::setNames(c(4, 3, 2, 1, -5, -6, -7, -8), rev(letters[1:8])))
  de <- data.frame(gene_id = c(names(ranks$NK), names(ranks$T), NA_character_),
                   group = c(rep(c("NK", "T"), each = 8), "T"),
                   score = c(ranks$NK, ranks$T, 99))
  sets <- list(top = letters[1:4], bottom = letters[5:8])
  gs <- data.frame(term = c(rep(names(sets), lengths(sets)), rep("whole", 8)),
                   gene = c(unlist(sets, use.names = FALSE), letters[1:8]))
  input <- prepareGSEA(de, "score", ranked_scope = "all_tested")
  expect_output(print(input), "excluded_rows")
  expect_identical(input$summary$excluded_rows, c(0L, 1L))
  novice <- compareGSEA(input, gs, min_gset_size = 2, reference = "NK", seed = 17L)
  expert <- compareGSEA(ranks, gs, min_gset_size = 2, reference = "NK", seed = 17L,
                        ranked_scope = "all_tested")
  expect_identical(novice$results, expert$results)
  expect_output(print(novice), "p_value_unavailable")
  view <- gseaPathway(novice, "top")
  expect_identical(view$comparison$direction, "opposite")
  expect_equal(view$comparison$shared_genes, 4)
  whole <- gseaPathway(novice, "whole")
  expect_identical(whole$comparison$direction, "unavailable")
  expect_identical(whole$comparison$reference_status, "covers_ranking")
  expect_true(all(is.na(whole$results$p_adjust)))
  expect_error(gseaPathway(novice, "absent"), "term ID")
  archived <- unclass(novice)
  expect_identical(gseaPathway(archived, "top"), view)

  set.seed(17L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  direct <- fgsea::fgseaMultilevel(sets, ranks$NK, minSize = 2L, maxSize = 500L,
                                   BPPARAM = BiocParallel::SerialParam())
  expected <- direct[match(names(sets), direct$pathway), ]
  actual <- subset(expert$results, group == "NK" & status == "tested")
  expect_equal(actual$NES, expected$NES)
  expect_equal(actual$p_value, expected$pval)
  expect_equal(actual$p_adjust, stats::p.adjust(expected$pval, "BH"))
  expect_identical(view$leading_edge$gene_id[view$leading_edge$group == "NK"],
                   expected$leadingEdge[[1L]])
})

test_that("independent GSEA groups produce the same results with two workers", {
  skip_if_not_installed("fgsea")
  skip_if_not_installed("BiocParallel")
  skip_on_os("windows")
  scores <- stats::setNames(c(8, 7, 6, 5, -1, -2, -3, -4), letters[1:8])
  rankings <- list(NK = scores, T = sort(-scores, decreasing = TRUE))
  sets <- data.frame(term = rep(c("top", "bottom"), each = 4), gene = letters[1:8])
  serial <- compareGSEA(rankings, sets, min_gset_size = 2, reference = "NK", seed = 17L)
  concurrent <- do.call(compareGSEA, utils::modifyList(serial$inputs, list(workers = 2L)))
  tables <- c("results", "leading_edge", "comparison", "edge_comparison")
  expect_identical(concurrent[tables], serial[tables])
})

test_that("GSEA preparation points single-contrast users to the group column", {
  de <- data.frame(gene_id = c("a", "b"), stat = c(1, -1))
  expect_error(prepareGSEA(de), "add one group label for a single contrast")
  expect_error(prepareGSEA(de, group_col = "contrast"), "Missing DE columns:.*contrast")
})
