test_that("correlation retains only complete independent pairs", {
  d <- data.frame(sample = letters[1:5], patient = LETTERS[1:5],
                  rna = c(3, 1, 4, 2, NA), protein = c(1, 3, 2, 4, 5))
  x <- genCor(data = d, x = "rna", y = "protein", method = "pearson")
  ref <- cor.test(d$rna[1:4], d$protein[1:4])
  expect_equal(x$summary$estimate, unname(ref$estimate))
  expect_equal(x$summary$p, ref$p.value)
  expect_equal(c(x$summary$lower, x$summary$upper), as.numeric(ref$conf.int))
  expect_equal(x$data$sample, d$sample[1:4])
  expect_equal(x$summary$excluded, 1)
  expect_error(genCor(data = d, x = "rnaa", y = "protein"), "rnaa.*Choices include.*rna.*protein")
  expect_s3_class(plotCor(x), "ggplot")
  d$patient[2] <- "A"
  expect_error(genCor(data = d, x = "rna", y = "protein"), "unique.*patient")
  d$gene <- c(rep("CD274", 4), "STAT1")
  expect_error(genCor(data = d, x = "rna", y = "protein"), "Select one gene")
})

test_that("grouped correlation uses the same rows before and after adjustment", {
  d <- data.frame(sample_type = rep(c("Primary", "Metastatic"), each = 9L),
                  patient = rep(letters[1:9], 2),
                  x = c(1:9, 9:1), y = rep(c(5, 2, 6, 3, 7, 9, 8, 1, 4), 2),
                  purity = rep(c(7, 5, 2, 4, 3, 9, 8, 6, NA), 2))
  d$sample_type[1] <- NA
  set.seed(247)
  r <- genCor(data = d, x = "x", y = "y", by = "sample_type", adjust = "purity", boot = 200)
  expect_equal(r$summary$pairs, c(7, 7, 8, 8))
  expect_equal(r$summary$excluded, rep(1, 4))
  expect_equal(r$missing_group, 1)
  first <- r$data$group == "Primary"
  ref <- cor(cbind(r$data[first, c("x", "y")], r$covariates[first, , drop = FALSE]),
             method = "spearman")
  partial <- (ref[1, 2] - ref[1, 3] * ref[2, 3]) /
    sqrt((1 - ref[1, 3]^2) * (1 - ref[2, 3]^2))
  expect_equal(r$summary$estimate[1:2], c(ref[1, 2], partial))
  expect_s3_class(plotCor(r), "ggplot")
  expect_equal(ggplot2::ggplot_build(plotCor(r))$data[[3L]]$x, r$summary$estimate)
  d$patient[3] <- d$patient[2]
  expect_error(genCor(data = d, x = "x", y = "y", by = "sample_type", boot = 100), "unique.*patient")
})

test_that("missing measurements and degenerate adjustments stay visible", {
  d <- data.frame(study = rep(c("observed", "missing", "sparse"), c(6, 6, 3)),
                  a = c(1:6, rep(NA, 6), 1:3), b = c(1, 6, 2:5, 1:9),
                  c = c(1:6, 1:9))
  r <- genCor(data = d, x = "a", y = "b", by = "study", adjust = "c", boot = 100)
  expect_equal(r$summary$pairs, c(6, 6, 0, 0, 3, 3))
  expect_true(all(is.na(r$summary$estimate[c(2:4, 6)])))
  expect_equal(r$summary$status[3L], "Too few complete pairs")
  expect_error(genCor(data = d, x = "a", y = "b", by = "study", adjust = "a", boot = 100),
               "distinct columns")
})

test_that("survival preserves tie assignment, exclusions and risk counts", {
  d <- data.frame(patient = letters[1:9], expression = c(1:4, 4, 5:7, NA),
                  time = c(1, 4, 6, 8, 6, 4, 7, 9, 3),
                  event = c(0, 1, 1, 0, 1, 1, 0, 1, 1))
  s <- genSurv(data = d)
  expect_equal(s$cutoff, 4)
  expect_error(genSurv(data = d, time = "followup"), "followup.*Choices include.*time.*event")
  expect_equal(s$summary$n, c(5, 3))
  expect_equal(s$summary$events, c(3, 2))
  expect_equal(s$excluded, 1)
  ref <- survival::survdiff(survival::Surv(time, event) ~ group, data = s$data)
  expect_equal(s$logrank_p, pchisq(ref$chisq, 1, lower.tail = FALSE))
  ref <- survival::coxph(survival::Surv(time, event) ~ scale(value), data = s$data)
  expect_equal(s$cox$hr, unname(exp(coef(ref))))
  p <- plotSurv(s)
  risk <- p[[2]]$data
  expected <- mapply(function(t, g) sum(d$time[1:8] >= t &
                                          ifelse(d$expression[1:8] <= 4, "Low", "High") == g),
                     risk$time, as.character(risk$group))
  expect_equal(risk$n, expected)
  d$patient[2] <- "a"
  expect_error(genSurv(data = d), "unique.*patient")
  d$event[1] <- 2
  expect_error(genSurv(data = d), "event must be 0 or 1")
})

test_that("noninformative follow-up still produces survival curves", {
  d <- data.frame(expression = 1:4, time = rep(1, 4), event = rep(1, 4))
  s <- genSurv(data = d)
  expect_true(is.na(s$logrank_p))
  expect_equal(s$summary$events, c(2, 2))
  d$event <- rep(0, 4)
  expect_error(genSurv(data = d), "observed event")
})
