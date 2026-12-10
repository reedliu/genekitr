mockMut <- function(shift = 0) {
  function(id, study = "SKCM", output = "samples", expr = NULL, meth = NULL, cna = NULL, classify = FALSE) {
    n <- 8L
    out <- data.frame(gene = id, sample = paste0("S", seq_len(n)), patient = paste0("P", seq_len(n)),
                      sample_type = rep(c("Metastatic", "Primary Solid Tumor"), c(6L, 2L)),
                      status = "no_mutation_reported", stringsAsFactors = FALSE)
    out[[paste0("expression_", expr)]] <- c(1, 2, 3, 4, 5, 6, 7, NA) + shift
    for (i in seq_along(meth)) out[[paste0("methylation_", meth[i])]] <- c(0.9, 0.7, 0.8, 0.5, 0.3, 0.1, 0.2, 0.4) +
      if (i == 2L) c(0, 0, 0, 0, 0, NA, 0, 0) else 0
    attr(out, "provenance") <- list(source = "cBioPortal TCGA PanCancer Atlas", study = "skcm_mock",
                                    study_import = "2026-11-10", retrieved = as.character(Sys.Date()),
                                    expression_profile = "rna", expression_unit = "RSEM")
    out
  }
}

probePlan <- function() {
  list(plan_version = "0.1", id = "p1", task = "meth_rna",
       slots = list(genes = list(value = "CD274", origin = "user"), study = list(value = "SKCM"),
                    probe = list(value = "cg1"), sample_type = list(value = "Metastatic")),
       steps = list(
         list(id = "s1", call = "genMut", args = list(id = "{genes}", study = "{study}", expr = "{genes}", meth = "{probe}")),
         list(id = "s2", from = "s1", keep = list(list(column = "sample_type", op = "equals", value = "{sample_type}"))),
         list(id = "s3", call = "genCor", args = list(data = list(step = "s2"), x = "methylation_{probe}",
                                                      y = "expression_{genes}"))),
       main = "s3")
}

test_that("checkPlan rejects unregistered calls, invalid values and ungrounded genes", {
  p <- probePlan()
  expect_equal(nrow(checkPlan(p)), 0L)
  bad <- p; bad$steps[[1]]$call <- "system"
  expect_match(checkPlan(bad)$problem, "not an allowed function")
  bad <- p; bad$steps[[1]]$args$id <- "SOX2"
  expect_match(checkPlan(bad)$problem, "gene slot")
  bad <- p; bad$slots$genes$value <- c("CD274"); bad$steps[[1]]$args$expr <- "{genes}"; bad$steps[[1]]$args$output <- "everything"
  expect_match(checkPlan(bad)$problem, "Invalid value")
  bad <- p; bad$steps[[3]]$args$by <- "sample_type"
  expect_match(checkPlan(bad)$problem, "seed")
  bad <- p; bad$steps[[2]]$from <- "s9"
  expect_match(checkPlan(bad)$problem, "not defined before")
  bad <- p; bad$steps[[3]]$args$x <- "methylation_{probes}"
  expect_match(checkPlan(bad)$problem, "no slot")
  bad <- p; bad$steps[[2]]$id <- "s1"
  expect_true(any(grepl("Duplicate", checkPlan(bad)$problem)))
})

test_that("plans survive a JSON round trip and hide the question by default", {
  p <- askNormalize(c(probePlan(), list(question = "private question")))
  path <- withr::local_tempfile(fileext = ".json")
  writePlan(p, path)
  q <- readPlan(path)
  expect_null(q$question)
  p$question <- NULL
  expect_identical(q, p)
  for (f in list.files(system.file("extdata", "plans", package = "genekitr"), full.names = TRUE)) {
    expect_equal(nrow(checkPlan(readPlan(f))), 0L, info = basename(f))
  }
})

test_that("frozen runs replay offline, reject edits and record changed data", {
  local_mocked_bindings(genMut = mockMut())
  dir <- file.path(withr::local_tempdir(), "frozen")
  online <- runPlan(probePlan(), freeze = dir)
  expect_equal(online$main$summary$pairs, 6L)
  expect_equal(online$requests$fields, "id=CD274; study=SKCM; expr=CD274; meth=cg1")
  expect_true(all(file.exists(file.path(dir, c("manifest.json", "plan.json", "script.R", "s1.rds")))))
  expect_error(runPlan(probePlan(), freeze = dir), "already holds")

  local_mocked_bindings(genMut = function(...) stop("network used"))
  offline <- runPlan(readPlan(file.path(dir, "plan.json")), frozen = dir)
  expect_equal(offline$main$summary, online$main$summary)
  expect_equal(offline$versions$mode, "frozen")
  expect_null(offline$requests)
  expect_error(runPlan(editPlan(probePlan(), probe = "cg2"), frozen = dir), "differs from the frozen call")

  env <- new.env()
  eval(parse(text = sub("^frozen <- .*$", paste0("frozen <- \"", dir, "\""),
                        readLines(file.path(dir, "script.R")))), envir = env)
  expect_equal(env$s3$summary, online$main$summary)

  local_mocked_bindings(genMut = mockMut(shift = 1))
  refreshed <- runPlan(probePlan(), frozen = dir, refresh = TRUE)
  expect_true(refreshed$versions$changed_since_frozen)
  local_mocked_bindings(genMut = mockMut())
  expect_false(runPlan(probePlan(), frozen = dir, refresh = TRUE)$versions$changed_since_frozen)
})

test_that("filter values must exist in the data", {
  local_mocked_bindings(genMut = mockMut())
  p <- editPlan(probePlan(), sample_type = "Metastasis")
  expect_error(runPlan(p), "'Metastasis' not found in column 'sample_type'.*Metastatic")
})

test_that("editPlan records the parent and the edited slot", {
  p <- editPlan(probePlan(), probe = "cg2")
  expect_equal(p$parent, "p1")
  expect_equal(p$slots$probe$origin, "edit")
  expect_match(planScript(p), "meth = \"cg2\"")
  expect_error(editPlan(probePlan(), probes = "cg2"), "Unknown slot")
})

test_that("compareResults flags different samples and shared-sample plans fix them", {
  local_mocked_bindings(genMut = mockMut())
  a <- runPlan(probePlan())
  b <- runPlan(askNormalize(within(probePlan(), {
    id <- "p2"
    slots$probe_b <- list(value = "cg2")
    steps[[1]]$args$meth <- c("{probe}", "{probe_b}")
    steps[[3]]$args$x <- "methylation_{probe_b}"
  })))
  cmp <- compareResults(a, b)
  expect_equal(cmp$samples$pairs, c(6L, 5L))
  expect_equal(cmp$samples$shared, c(5L, 5L))
  expect_match(cmp$notes[1], "different samples")

  common <- askNormalize(within(probePlan(), {
    id <- "p3"
    slots$probe_b <- list(value = "cg2")
    steps[[1]]$args$meth <- c("{probe}", "{probe_b}")
    steps[[3]] <- list(id = "s3", from = "s2", complete = TRUE,
                       columns = c("expression_{genes}", "methylation_{probe}", "methylation_{probe_b}"))
    steps[[4]] <- list(id = "s4", call = "genCor", args = list(data = list(step = "s3"), x = "methylation_{probe}",
                                                               y = "expression_{genes}"))
    main <- "s4"
  }))
  r <- runPlan(common)
  shared <- r$tables$s3
  expect_equal(nrow(shared), 5L)
  expect_equal(r$main$summary$estimate,
               unname(stats::cor(shared$methylation_cg1, shared$expression_CD274, method = "spearman")))
})

test_that("own tables are read locally and absent genes are reported", {
  path <- withr::local_tempfile(fileext = ".csv")
  utils::write.csv(data.frame(SYMBOL = c("Mbp", "Plp1"), log2fc = c(-1, 2)), path, row.names = FALSE)
  x <- structure(list(choices = data.frame(choice = 2L, precheck = "needs your table"),
                      choice_plans = list(`2` = askTemplateOwn(c("Mbp", "Pdgfra"), "e1"))), class = "gk_result")
  expect_error(choosePlan(x, 2), "Supply data")
  p <- choosePlan(x, 2, data = path)
  expect_equal(p$slots$gene_col$value, "SYMBOL")
  r <- runPlan(p)
  expect_equal(r$main$SYMBOL, "Mbp")
  expect_match(r$cautions, "Not in your table: Pdgfra")
  expect_null(r$requests)
  utils::write.csv(data.frame(gene = "Mbp", symbol = "Mbp"), path, row.names = FALSE)
  expect_error(choosePlan(x, 2, data = path), "Which column")
})

test_that("developmental stages sort by age", {
  stages <- c("1 yrs", "8 pcw", "4 mos", "37 pcw")
  expect_equal(stages[order(askStageDays(stages))], c("8 pcw", "37 pcw", "4 mos", "1 yrs"))
  mouse <- c("P4", "E18.5", "E11.5", "P56")
  expect_equal(mouse[order(askStageDays(mouse))], c("E11.5", "E18.5", "P4", "P56"))
})

test_that("a failed network step names the step and saves nothing", {
  local_mocked_bindings(genMut = function(...) stop("The public API returned HTTP 429."))
  dir <- file.path(withr::local_tempdir(), "frozen")
  expect_error(runPlan(probePlan(), freeze = dir), "Step 's1' \\(genMut\\) could not get data: .*429")
  expect_false(file.exists(file.path(dir, "manifest.json")))
})

test_that("frozen runs keep a verified copy of local tables", {
  path <- withr::local_tempfile(fileext = ".csv")
  utils::write.csv(data.frame(gene = c("Mbp", "Plp1"), log2fc = c(-1, 2)), path, row.names = FALSE)
  x <- structure(list(choices = data.frame(choice = 2L, precheck = "needs your table"),
                      choice_plans = list(`2` = askTemplateOwn(c("Mbp", "Pdgfra"), "e1"))), class = "gk_result")
  p <- choosePlan(x, 2, data = path)
  dir <- file.path(withr::local_tempdir(), "frozen")
  online <- runPlan(p, freeze = dir)
  unlink(path)
  offline <- runPlan(readPlan(file.path(dir, "plan.json")), frozen = dir)
  expect_equal(offline$main, online$main)
  env <- new.env()
  eval(parse(text = sub("^frozen <- .*$", paste0("frozen <- \"", dir, "\""),
                        readLines(file.path(dir, "script.R")))), envir = env)
  expect_equal(env$s2, online$main)
})

test_that("planScript refuses a frozen folder that no longer matches the plan", {
  local_mocked_bindings(genMut = mockMut())
  dir <- file.path(withr::local_tempdir(), "frozen")
  runPlan(probePlan(), freeze = dir)
  edited <- editPlan(probePlan(), probe = "cg2")
  run_error <- tryCatch(runPlan(edited, frozen = dir), error = conditionMessage)
  expect_match(run_error, "differs from the frozen call")
  expect_error(planScript(edited, frozen = dir), run_error, fixed = TRUE)
  expect_error(planScript(edited, frozen = dir, file = file.path(dir, "edited.R")), "differs from the frozen call")
  expect_false(file.exists(file.path(dir, "edited.R")))
  expect_match(planScript(edited), "meth = \"cg2\"")

  rds <- file.path(dir, "s1.rds")
  x <- readRDS(rds); x$expression_CD274[1] <- 99; saveRDS(x, rds)
  expect_error(planScript(probePlan(), frozen = dir), "SHA-256")
})

test_that("planScript writes every line of titles and notes as comments", {
  local_mocked_bindings(genMut = mockMut())
  p <- probePlan()
  p$title <- "Line one\nstop(\"title ran\")\r\nx <- 1"
  p$steps[[2]]$note <- "keep metastases\nstop(\"note ran\")"
  p$id <- "p1"
  p <- askNormalize(p)
  script <- planScript(p)
  lines <- strsplit(script, "\n", fixed = TRUE)[[1]]
  for (text in c("stop(\"title ran\")", "x <- 1", "stop(\"note ran\")")) {
    expect_true(paste0("# ", text) %in% lines, info = text)
    expect_false(text %in% lines, info = text)
  }
  exprs <- parse(text = script)
  expect_false(any(grepl("ran", vapply(exprs, function(e) paste(deparse(e), collapse = ""), character(1)))))
  env <- new.env()
  expect_silent(eval(exprs[-1], envir = env))
  expect_equal(env$s3$summary$pairs, 6L)

  dir <- file.path(withr::local_tempdir(), "frozen")
  runPlan(p, freeze = dir)
  frozen_exprs <- parse(file.path(dir, "script.R"))
  expect_false(any(grepl("ran", vapply(frozen_exprs, function(e) paste(deparse(e), collapse = ""), character(1)))))
})
