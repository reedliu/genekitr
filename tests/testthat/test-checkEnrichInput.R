qc_geneset <- function() {
  data.frame(term = c("T1", "T1", "T1", "T2", "T2", "T2"),
             gene = c("A", "B", "B", "B", "C", "D"))
}

test_that("complete rankings report exact unique term coverage without modifying input", {
  ranks <- c(A = 3, B = 1, C = -1, D = -2)
  original <- ranks
  x <- checkEnrichInput(ranks, geneset = qc_geneset(), ranked_scope = "all_tested",
                        min_gset_size = 2)
  expect_true(x$ready)
  expect_equal(nrow(x$issues), 0)
  expect_identical(ranks, original)
  expect_equal(x$term_coverage$reference_size, c(2L, 3L))
  expect_equal(x$term_coverage$tested_size, c(2L, 3L))
  expect_equal(x$term_coverage$input_overlap, c(2L, 3L))
  expect_equal(x$summary$n_usable_annotated, 4L)
  expect_identical(x$input_audit$input_row_id, 1:4)
})

test_that("unsorted, duplicated and nonfinite ranking problems remain inspectable", {
  ranks <- c(A = 1, A = 3, B = Inf, C = NA_real_, D = NaN, E = -1)
  x <- checkEnrichInput(ranks)
  expect_false(x$ready)
  expect_true(all(c("duplicate_id", "nonfinite_score", "unsorted_ranking") %in% x$issues$code))
  expect_equal(x$summary$n_nonfinite_scores, 3L)
  expect_equal(x$summary$n_duplicate_id_rows, 2L)
  expect_equal(nrow(x$input_audit), length(ranks))
  expect_identical(x$input_audit$score, unname(ranks))
})

test_that("unnamed, blank and empty inputs do not masquerade as valid rankings", {
  expect_false(checkEnrichInput(c(2, -1))$ready)
  x <- checkEnrichInput(stats::setNames(c(2, 1, -1), c("A", "", NA)))
  expect_equal(sum(!x$input_audit$valid_id), 2L)
  expect_true("missing_id" %in% x$issues$code)
  empty <- checkEnrichInput(numeric(), geneset = qc_geneset())
  expect_false(empty$ready)
  expect_equal(nrow(empty$input_audit), 0L)
  expect_true("empty_input" %in% empty$issues$code)
})

test_that("ties, scope and one-sided scores are disclosed rather than silently fixed", {
  x <- checkEnrichInput(c(A = 3, B = 3, C = 1), ranked_scope = "significant_only")
  expect_true(x$ready)
  expect_true(all(c("tied_scores", "prefiltered_ranking", "one_sided_scores") %in% x$issues$code))
  expect_equal(x$summary$n_tied_score_rows, 2L)
  expect_true("ranking_scope_unknown" %in% checkEnrichInput(c(A = 2, B = -1))$issues$code)
  expect_true("constant_ranking" %in% checkEnrichInput(c(A = 0, B = 0))$issues$code)
})

test_that("ORA separates supplied, effective annotated, and foreground populations", {
  gs <- qc_geneset()
  x <- checkEnrichInput(c("A", "A", "X"), method = "ORA",
                        universe = c("A", "B", "X"), geneset = gs,
                        min_gset_size = 1)
  expect_true(x$ready)
  expect_equal(x$summary$n_background_unique, 3L)
  expect_equal(x$summary$n_effective_background, 2L)
  expect_equal(x$summary$n_unique_usable_ids, 2L)
  expect_equal(x$summary$n_usable_annotated, 1L)
  expect_equal(x$term_coverage$tested_size, c(2L, 1L))
  expect_equal(x$term_coverage$input_overlap, c(1L, 0L))
  expect_identical(x$input_audit$in_background, c(TRUE, TRUE, TRUE))
  expect_identical(x$input_audit$in_geneset, c(TRUE, TRUE, FALSE))
  expect_true(all(c("duplicate_id", "unannotated_input") %in% x$issues$code))
  expect_equal(x$metadata$background_source, "user_supplied")
})

test_that("foreground outside background cannot silently pass", {
  x <- checkEnrichInput(c("A", "C"), method = "ORA", universe = c("A", "B"),
                        geneset = qc_geneset(), min_gset_size = 1)
  expect_false(x$ready)
  expect_true("foreground_outside_background" %in% x$issues$code)
  expect_identical(x$input_audit$in_background, c(TRUE, FALSE))
  expect_equal(x$term_coverage$input_overlap, c(1L, 0L))
})

test_that("background omissions, missing entries, duplicates and whitespace are explicit", {
  default <- checkEnrichInput("A", method = "ORA", geneset = qc_geneset(),
                              min_gset_size = 1)
  expect_equal(default$summary$n_effective_background, 4L)
  expect_true("background_not_supplied" %in% default$issues$code)
  expect_null(default$background_audit)
  x <- checkEnrichInput(" A ", method = "ORA", universe = c("A", "A", NA, " B "),
                        geneset = qc_geneset(), min_gset_size = 1)
  expect_false(x$ready)
  expect_true(all(c("padded_id", "missing_background_id", "duplicate_background_id",
                    "padded_background_id") %in% x$issues$code))
  expect_equal(nrow(x$background_audit), 4L)
  expect_equal(x$input_audit$input_id, " A ")
  expect_false(checkEnrichInput("A", method = "ORA", universe = character())$ready)
})

test_that("empty and size-ineligible collections return stable diagnostic tables", {
  empty_gs <- data.frame(term = character(), gene = character())
  x <- checkEnrichInput(c(A = 2, B = -1), geneset = empty_gs)
  expect_false(x$ready)
  expect_equal(nrow(x$term_coverage), 0L)
  expect_true(all(c("no_geneset_overlap", "no_eligible_terms") %in% x$issues$code))
  y <- checkEnrichInput(c(A = 2, B = -1), geneset = qc_geneset(), min_gset_size = 3)
  expect_true("no_eligible_terms" %in% y$issues$code)
  list_gs <- list(geneset = qc_geneset(), organism = "synthetic")
  expect_equal(checkEnrichInput(c(A = 2, B = -1), geneset = list_gs,
                                min_gset_size = 1)$term_coverage$reference_size, c(2L, 3L))
})

test_that("bad gene-set rows are errors, while unassessed coverage stays unknown", {
  gs <- data.frame(term = c("T1", NA), gene = c("A", "B"))
  x <- checkEnrichInput(c(A = 2, B = -1), geneset = gs, min_gset_size = 1)
  expect_false(x$ready)
  expect_true("invalid_geneset_row" %in% x$issues$code)
  unknown <- checkEnrichInput(c(A = 2, B = -1))
  expect_null(unknown$term_coverage)
  expect_true(is.na(unknown$summary$n_usable_annotated))
  expect_true(all(is.na(unknown$input_audit$in_geneset)))
  expect_true("geneset_not_checked" %in% unknown$issues$code)
})

test_that("ORA eligibility requires foreground overlap, not just large background terms", {
  gs <- data.frame(term = c("small", "large", "large"), gene = c("A", "B", "C"))
  x <- checkEnrichInput("A", method = "ORA", universe = c("A", "B", "C"),
                        geneset = gs, min_gset_size = 2)
  expect_false(x$ready)
  expect_true("no_eligible_term_overlap" %in% x$issues$code)
})

test_that("type and method contracts fail clearly", {
  expect_error(checkEnrichInput(c("A", "B")), "numeric ranking")
  expect_error(checkEnrichInput(c(A = 2+1i)), "numeric ranking")
  expect_error(checkEnrichInput(list("A"), method = "ORA"), "identifier vector")
  expect_error(checkEnrichInput(c(A = 2), universe = "A"), "ORA only")
  expect_error(checkEnrichInput("A", method = "ORA", universe = list("A")), "universe")
  expect_error(checkEnrichInput(c(A = 2), geneset = list()), "term/gene")
  expect_error(checkEnrichInput(c(A = 2), min_gset_size = 2, max_gset_size = 1), "bounds")
  expect_error(checkEnrichInput(c(A = 2), min_gset_size = NA_real_), "bounds")
  expect_error(checkEnrichInput(c(A = 2), min_gset_size = 1.5), "bounds")
  expect_error(checkEnrichInput(c(A = 2), min_gset_size = 1+1i), "bounds")
})
