test_that("complete DE exports retain the actual selection universe by group", {
  de <- data.frame(gene = c("a", "b", "c", "d", "e", "a", "f", NA, "g", "h"),
                   cluster = c(rep("NK", 5), rep("T", 5)),
                   avg_log2FC = c(2, -1.5, 0, 3, Inf, 1, -2, 3, 0, 1),
                   p_val_adj = c(0.01, 0.05, 1, NA, 0.03, 0.04, 0.03, 0.01, 0, 0.8),
                   allowed = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, NA, TRUE, TRUE, TRUE))
  prep <- function(direction = "both", eligible = "allowed") {
    prepareORA(de, "gene", "cluster", "avg_log2FC", "p_val_adj",
               eligible_col = eligible, direction = direction, effect_cutoff = 1.5)
  }
  x <- prep()
  expect_identical(x$gene_lists, list(NK = c("a", "b"), T = character()))
  expect_identical(x$universe, list(NK = c("a", "b", "c"), T = c("g", "h")))
  expect_identical(x$audit$input_row_id, seq_len(nrow(de)))
  expect_identical(x$audit$status, c("selected", "selected", "background_only",
    "unavailable_statistics", "unavailable_statistics", "ineligible",
    "unknown_eligibility", "missing_gene", "background_only", "background_only"))
  expect_identical(prep("up")$gene_lists$NK, "a")
  expect_identical(prep("down", NULL)$gene_lists, list(NK = "b", T = "f"))
  gs <- data.frame(term = c("1", "1", "2"), gene = c("a", "g", "b"))
  result <- compareORA(x$gene_lists, x$universe, gs, min_gset_size = 1, reference = "NK")
  expect_identical(result$groups$status, c("tested", "empty_foreground"))
  expect_identical(result$comparison$same_background, rep(FALSE, 2))
})

test_that("duplicate mapped IDs and invalid probabilities need correction", {
  de <- data.frame(gene_id = c("ID", "ID"), group = c("A", "A"),
                   log2fc = c(1, -1), p_adjust = c(0.01, 0.03))
  expect_error(prepareORA(de), "Duplicate mapped gene 'ID' in group 'A'")
  de$group[2] <- "B"
  expect_equal(prepareORA(de)$summary$foreground_size, c(1L, 1L))
  de$p_adjust[2] <- 1.1
  expect_error(prepareORA(de), "between zero and one")
})
