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
  expect_s3_class(plotCor(x), "ggplot")
  d$patient[2] <- "A"
  expect_error(genCor(data = d, x = "rna", y = "protein"), "unique.*patient")
  d$gene <- c(rep("CD274", 4), "STAT1")
  expect_error(genCor(data = d, x = "rna", y = "protein"), "Select one gene")
})

test_that("survival preserves tie assignment, exclusions and risk counts", {
  d <- data.frame(patient = letters[1:9], expression = c(1:4, 4, 5:7, NA),
                  time = c(1, 4, 6, 8, 6, 4, 7, 9, 3),
                  event = c(0, 1, 1, 0, 1, 1, 0, 1, 1))
  s <- genSurv(data = d)
  expect_equal(s$cutoff, 4)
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
