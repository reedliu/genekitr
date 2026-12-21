test_that("compareORA tests the full eligible family and traces contributors", {
  gs <- data.frame(term = c(rep("small", 2), rep("large", 3), "duplicate", "duplicate"),
                   gene = c("a", "b", "c", "d", "e", "a", "a"))
  background <- letters[1:20]
  foregrounds <- list(first = c("a", "b", "b"), second = c("b", "c"), invalid = "z")
  x <- compareORA(foregrounds, background, gs, min_gset_size = 2,
                  ora_background = "supplied", reference = "first")
  first <- subset(x$results, group == "first")
  expect_identical(first$term_size, c(2L, 3L, 1L))
  expect_equal(first$p_value, c(1 / choose(20, 2), 1, NA))
  expect_equal(first$p_adjust, c(2 / choose(20, 2), 1, NA))
  expect_identical(first$status, c("tested", "tested", "outside_size"))
  expect_true(all(is.na(x$results$p_value[x$results$group == "invalid"])))
  expect_identical(x$groups$status, c("tested", "tested", "invalid_input"))
  expect_equal(x$contributors$gene_id[x$contributors$term_id == "small"], c("a", "b", "b"))
  small <- subset(x$comparison, group == "second" & term_id == "small")
  expect_identical(small$status, "lost")
  expect_equal(c(small$shared_genes, small$added_genes, small$lost_genes), c(1, 0, 1))
  expect_identical(do.call(compareORA, x$inputs)$results, x$results)

  all_groups <- do.call(compareORA, utils::modifyList(x$inputs, list(adjust_scope = "all_groups")))
  p <- all_groups$results
  expect_equal(p$p_adjust[!is.na(p$p_value)], stats::p.adjust(p$p_value[!is.na(p$p_value)], "BH"))
})

test_that("compareORA uses the declared background and keeps untested groups", {
  gs <- data.frame(term = c("A", "B"), gene = c("a", "b"))
  annotated <- compareORA(list(empty = character(), outside_annotation = "c"),
                          c("a", "b", "c"), gs, min_gset_size = 1)
  expect_equal(annotated$background, c("a", "b"))
  expect_true(all(annotated$groups$status == "empty_foreground"))
  expect_equal(nrow(annotated$contributors), 0L)

  supplied <- compareORA(list(empty = character(), outside_annotation = "c"),
                         c("a", "b", "c"), gs, min_gset_size = 1,
                         ora_background = "supplied", reference = "empty")
  expect_equal(supplied$background, c("a", "b", "c"))
  expect_equal(supplied$results$p_value, c(NA, NA, 1, 1))
  expect_true(all(supplied$comparison$status == "not_comparable"))
  expect_error(compareORA(list(x = "a"), c("a", NA), gs), "Missing|missing")
})

test_that("group-specific ORA uses the correct denominator and term family", {
  gs <- data.frame(term = c("t1", "t1", "t2", "t2"), gene = c("a", "b", "c", "d"))
  background <- list(T = c("a", "c", "d"), NK = letters[1:8], empty = character())
  x <- compareORA(list(NK = "a", T = "c", empty = character()), background,
                  gs, min_gset_size = 2, ora_background = "supplied",
                  reference = "NK")
  expect_identical(names(x$background), c("NK", "T", "empty"))
  expect_equal(x$groups$background_size, c(8, 3, 0))
  expect_equal(x$results$p_value, c(2 / 8, 1, NA, 2 / 3, NA, NA))
  expect_identical(x$comparison$same_background, rep(FALSE, 4))
  expect_identical(x$comparison$status,
                   c("not_comparable", "neither_significant", rep("not_comparable", 2)))
  expect_error(compareORA(list(NK = "a"), list(T = "a"), gs), "one identifier vector")
})
