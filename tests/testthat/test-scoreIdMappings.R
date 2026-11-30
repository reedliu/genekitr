mapping_benchmark_fixture <- function() {
  q <- data.frame(query_id = paste0("q", 1:6), input_id = c("A", "OLD_A", "B", "SHARED", "NONE", "NONE2"),
                  task = c("unique", "unique", "unique", "ambiguous", "negative", "negative"),
                  stratum = c("official", "alias", "official", "shared", "invalid", "invalid"),
                  cluster_id = c("gene1", "gene1", "gene2", "amb1", "neg1", "neg2"))
  truth <- data.frame(query_id = c("q1", "q2", "q3", "q4", "q4"),
                      target_id = c("1", "1", "2", "1", "2"))
  runs <- data.frame(tool = rep(c("a", "b"), each = 6), query_id = rep(q$query_id, 2),
                     status = c(rep("ok", 5), "error", rep("ok", 6)))
  p <- data.frame(tool = c(rep("a", 6), rep("b", 4)),
                   query_id = c("q1", "q2", "q3", "q4", "q4", "q5", "q1", "q3", "q3", "q4"),
                   target_id = c("1", "9", "2", "1", "2", "9", "1", "2", "9", "1"))
  list(q = q, truth = truth, runs = runs, predictions = p)
}
score_fixture <- function(f = mapping_benchmark_fixture()) {
  scoreIdMappings(f$q, f$truth, f$predictions, f$runs)
}

test_that("unique accuracy and yield distinguish completeness from correctness", {
  x <- score_fixture()
  m <- x$metrics[x$metrics$tool == "a" & x$metrics$task == "unique" & x$metrics$stratum == "ALL", ]
  expect_equal(m$return_coverage, 1)
  expect_equal(m$correct_yield, 2/3)
  expect_equal(m$selective_accuracy, 2/3)
  expect_equal(m$wrong_unique_yield, 1/3)
  m <- x$metrics[x$metrics$tool == "b" & x$metrics$task == "unique" & x$metrics$stratum == "ALL", ]
  expect_equal(m$return_coverage, 2/3)
  expect_equal(m$correct_yield, 1/3)
  expect_equal(m$selective_accuracy, 1)
  expect_equal(m$multivalued_yield, 1/3)
  expect_equal(m$candidate_precision, 2/3)
  expect_equal(m$candidate_recall, 2/3)
})

test_that("ambiguous set scoring penalizes omissions and forced uniqueness separately", {
  x <- score_fixture()
  a <- subset(x$metrics, tool == "a" & task == "ambiguous" & stratum == "ALL")
  b <- subset(x$metrics, tool == "b" & task == "ambiguous" & stratum == "ALL")
  expect_equal(a$exact_set_yield, 1)
  expect_equal(a$candidate_precision, 1)
  expect_equal(a$candidate_recall, 1)
  expect_equal(a$forced_unique_rate, 0)
  expect_equal(b$candidate_precision, 1)
  expect_equal(b$candidate_recall, .5)
  expect_equal(b$forced_unique_rate, 1)
  expect_true(is.na(b$correct_yield))
})

test_that("outages never earn correct rejection and safety denominators are explicit", {
  x <- score_fixture()
  a <- subset(x$metrics, tool == "a" & task == "negative" & stratum == "ALL")
  b <- subset(x$metrics, tool == "b" & task == "negative" & stratum == "ALL")
  expect_equal(a$n_error, 1)
  expect_equal(a$completion_rate, .5)
  expect_equal(a$false_acceptance_rate, 1)
  expect_equal(a$correct_rejection_yield, 0)
  expect_equal(b$false_acceptance_rate, 0)
  expect_equal(b$correct_rejection_yield, 1)
})

test_that("empty predictions have undefined selective accuracy, not fabricated precision", {
  f <- mapping_benchmark_fixture()
  f$predictions <- f$predictions[FALSE, ]
  x <- score_fixture(f)
  m <- subset(x$metrics, tool == "a" & task == "unique" & stratum == "ALL")
  expect_equal(m$correct_yield, 0)
  expect_true(is.na(m$selective_accuracy))
  expect_true(is.na(m$candidate_precision))
  expect_equal(m$candidate_recall, 0)
  f$runs$status <- "unsupported"
  x <- score_fixture(f)
  m <- subset(x$metrics, tool == "a" & task == "negative" & stratum == "ALL")
  expect_true(is.na(m$false_acceptance_rate))
  expect_equal(m$correct_rejection_yield, 0)
})

test_that("duplicates do not inflate pair metrics and query/tool order does not matter", {
  f <- mapping_benchmark_fixture()
  baseline <- score_fixture(f)
  f$predictions <- rbind(f$predictions, f$predictions)
  f$truth <- rbind(f$truth, f$truth)
  f$runs <- f$runs[nrow(f$runs):1, ]
  x <- score_fixture(f)
  keys <- c("tool", "task", "stratum")
  lhs <- baseline$metrics[do.call(order, baseline$metrics[keys]), ]
  rhs <- x$metrics[do.call(order, x$metrics[keys]), ]
  rownames(lhs) <- rownames(rhs) <- NULL
  expect_equal(lhs, rhs)
})

test_that("incomplete runs, task mismatch and failures containing outputs are rejected", {
  f <- mapping_benchmark_fixture()
  expect_error(scoreIdMappings(f$q, f$truth, f$predictions, f$runs[-1, ]), "Every tool")
  bad <- f$runs
  bad$status[1] <- "error"
  expect_error(scoreIdMappings(f$q, f$truth, f$predictions, bad), "cannot contain")
  f$q$task[1] <- "ambiguous"
  expect_error(score_fixture(f), "Truth target counts")
  f <- mapping_benchmark_fixture()
  f$predictions$target_id[1] <- NA
  expect_error(score_fixture(f), "missing or blank")
  f <- mapping_benchmark_fixture()
  f$q$stratum[1] <- "ALL"
  expect_error(score_fixture(f), "strata")
})

test_that("paired resampling uses gene clusters, is reproducible and restores RNG", {
  x <- score_fixture()
  set.seed(245)
  state <- .Random.seed
  z <- compareIdMappings(x, "a", "b", n_boot = 200, seed = 7)
  expect_identical(.Random.seed, state)
  expect_equal(z$n_queries, 3)
  expect_equal(z$n_clusters, 2)
  expect_equal(z$correct_yield_difference, 1/3)
  expect_equal(z, compareIdMappings(x, "a", "b", n_boot = 200, seed = 7))
  expect_lte(z$lower, z$correct_yield_difference)
  expect_gte(z$upper, z$correct_yield_difference)
  expect_error(compareIdMappings(x, "a", "a"), "Invalid")
  one <- compareIdMappings(x, "a", "b", stratum = "alias", n_boot = 100)
  expect_true(is.na(one$lower))
  expect_equal(one$interval_status, "insufficient_clusters")
})

test_that("new RNG state is removed when resampling starts without one", {
  had <- exists(".Random.seed", envir = .GlobalEnv)
  if (had) previous <- .Random.seed
  on.exit(if (had) assign(".Random.seed", previous, envir = .GlobalEnv) else
    if (exists(".Random.seed", envir = .GlobalEnv)) rm(".Random.seed", envir = .GlobalEnv))
  if (had) rm(".Random.seed", envir = .GlobalEnv)
  compareIdMappings(score_fixture(), "a", "b", n_boot = 100)
  expect_false(exists(".Random.seed", envir = .GlobalEnv))
})
