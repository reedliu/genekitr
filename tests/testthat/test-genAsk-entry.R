# genAsk() as the single entry point: run, answer, follow up, change, save and
# resume, with the network and the model mocked.

entryIntent <- function(task, genes = character(), ...) {
  x <- askCheckIntent(list(task = task, genes = as.list(genes), ...))
  x$model <- list(name = "mock", digest = "000000000000")
  x
}

entryDev <- function() {
  data.frame(gene = "TCF7L2",
             group = c("dorsal thalamus", "dorsal thalamus", "dorsal thalamus", "mediodorsal nucleus of thalamus",
                       "mediodorsal nucleus of thalamus", "hippocampus (hippocampal formation)", "striatum",
                       "striatum"),
             stage = c("8 pcw", "9 pcw", "12 pcw", "13 pcw", "16 pcw", "12 pcw", "12 pcw", "21 yrs"),
             expression = c(452, 620, 517, 423, 252, 2.4, 1.1, 30), q25 = NA, q75 = NA,
             n = c(1, 1, 3, 1, 3, 3, 2, 2), donors = c(1L, 1L, 3L, 1L, 3L, 3L, 2L, 2L),
             stringsAsFactors = FALSE)
}

entryMeth <- function() {
  set.seed(1)
  n <- 40
  m1 <- runif(n)
  data.frame(gene = "CD274", sample = paste0("S", seq_len(n)), patient = paste0("P", seq_len(n)),
             sample_type = rep(c("Metastatic", "Primary Solid Tumor"), c(30, 10)), status = "none",
             expression_CD274 = 100 - 50 * m1 + rnorm(n), methylation_cg02823866 = m1,
             methylation_cg15837913 = runif(n), stringsAsFactors = FALSE)
}

entryProbes <- function(id, ...) {
  data.frame(gene = id, probe = rep(c("cg02823866", "cg15837913"), each = 2), region = rep(c("TSS200", "TSS1500"), each = 2),
             sample_type = rep(c("Metastatic", "Primary Solid Tumor"), 2), total = c(30, 10), methylation_n = c(30, 10),
             paired_n = c(30, 10, 30, 10))
}

localEntry <- function(env = parent.frame()) {
  withr::local_options(genekitr.ask_run = TRUE, genekitr.ask_session = TRUE, genekitr.ask_lang = "auto",
                       genekitr.ask_local = FALSE, genekitr.ask_dir = withr::local_tempdir(.local_envir = env),
                       .local_envir = env)
  rm(list = ls(askSession), envir = askSession)
  withr::defer(rm(list = ls(askSession), envir = askSession), envir = env)
}

checkFacts <- function(x) {
  f <- x$answer$facts
  expect_gt(nrow(f), 0L)
  for (k in seq_len(nrow(f))) {
    value <- eval(parse(text = f$expr[k]), list(x = x))
    expect_identical(askFmt[[f$format[k]]](value), f$text[k], info = f$expr[k])
    expect_true(grepl(f$text[k], x$answer$text, fixed = TRUE), info = f$text[k])
  }
}

test_that("one request runs and answers in Chinese, and a follow-up reuses the data", {
  localEntry()
  calls <- 0L
  local_mocked_bindings(genExpr = function(id, atlas = "dev", org = "human", output = "full", ...) {
    if (output == "sources") return(NULL)
    calls <<- calls + 1L
    entryDev()
  })
  local_mocked_bindings(askIntent = function(question, previous) {
    entryIntent("dev_expression", "TCF7L2", organism = "human", stage = "12 pcw", region = "\u4eba\u8111")
  })
  r <- genAsk("\u53ea\u770b TCF7L2 \u5728\u4eba\u8111 12 pcw \u7684\u8868\u8fbe")
  expect_s3_class(r, "gk_result")
  expect_s3_class(r$main, "data.frame")
  expect_equal(unique(r$main$stage), "12 pcw")
  expect_match(r$answer$text, "BrainSpan \u53d7\u5b55\u540e 12 \u5468\u7684 3 \u4e2a\u6709\u6570\u636e\u8111\u533a\u4e2d")
  expect_match(r$answer$text, "\u80cc\u4fa7\u4e18\u8111\u7684 TCF7L2 \u8868\u8fbe\u4e2d\u4f4d\u6570\u6700\u9ad8\uff0c\u4e3a 517 RPKM\uff0c\u6765\u81ea 3 \u540d\u4f9b\u4f53")
  expect_match(r$answer$text, "\u76f8\u90bb\u4ea7\u524d\u65f6\u671f")
  checkFacts(r)
  expect_match(r$code, "genExpr")
  expect_output(print(r), "x\\$answer\\$facts")
  # The adjacent ages default to the region's own label and ask before adding the successor label.
  expect_match(r$answer$suggestions[[1]]$label, "\uff088 \u5468\u30019 \u5468\u300112 \u5468\uff09")
  q <- genAsk("\u90a3\u5c31\u770b\u76f8\u90bb\u51e0\u4e2a\u65f6\u671f")
  expect_s3_class(q, "gk_question")
  expect_equal(q$field, "plan_choice")
  expect_match(q$text, "\u76f8\u90bb\u65f6\u671f\u9ed8\u8ba4\u53ea\u67e5\u80cc\u4fa7\u4e18\u8111")
  expect_equal(q$options$label[1], "\u53ea\u770b\u80cc\u4fa7\u4e18\u8111")
  expect_equal(q$options$detail[1], "\u80cc\u4fa7\u4e18\u8111\uff1a8 pcw 1 \u540d\u30019 pcw 1 \u540d\u300112 pcw 3 \u540d\u4f9b\u4f53")
  expect_equal(q$options$detail[2], paste0("\u80cc\u4fa7\u4e18\u8111\uff1a8 pcw 1 \u540d\u30019 pcw 1 \u540d\u300112 pcw 3 \u540d\u4f9b\u4f53\uff1b",
                                           "\u4e18\u8111\u80cc\u5185\u4fa7\u6838\uff1a13 pcw 1 \u540d\u300116 pcw 3 \u540d\u4f9b\u4f53"))
  expect_equal(calls, 1L)
  r2 <- genAsk("1")
  expect_equal(calls, 1L)
  expect_equal(r2$versions$mode, "reused")
  expect_setequal(r2$main$stage, c("8 pcw", "9 pcw", "12 pcw"))
  expect_equal(unique(r2$main$group), "dorsal thalamus")
  expect_equal(r2$plan$parent, r$plan$id)
  expect_match(r2$changes$text, "\u65f6\u671f 12 pcw \u2192")
  expect_match(r2$changes$text, "\u8111\u533a\uff1a\u4ec5\u4fdd\u7559 \u80cc\u4fa7\u4e18\u8111")
  expect_true("region: restricted to dorsal thalamus" %in% askChanges(r$plan, r2$plan, "en")$changed)
  expect_false(grepl("\u4e18\u8111\u80cc\u5185\u4fa7\u6838", r2$answer$text))
  checkFacts(r2)
})

test_that("a follow-up that picks a suggestion keeps the conditions written with it", {
  localEntry()
  calls <- 0L
  local_mocked_bindings(genExpr = function(id, output = "full", ...) {
    if (output == "sources") return(NULL)
    calls <<- calls + 1L
    entryDev()
  })
  local_mocked_bindings(askIntent = function(question, previous) {
    if (!is.null(previous)) return(entryIntent("refine"))
    entryIntent("dev_expression", "TCF7L2", organism = "human", stage = "12 pcw")
  })
  r <- genAsk("\u770b TCF7L2 \u5728\u4eba\u8111 12 pcw \u7684\u8868\u8fbe")
  q <- genAsk("\u90a3\u5c31\u770b\u76f8\u90bb\u51e0\u4e2a\u65f6\u671f\uff0c\u6392\u9664 8 pcw")
  expect_s3_class(q, "gk_question")
  # Both choices already leave out 8 pcw.
  expect_equal(q$options$detail[1], "\u80cc\u4fa7\u4e18\u8111\uff1a9 pcw 1 \u540d\u300112 pcw 3 \u540d\u4f9b\u4f53")
  expect_false(any(grepl("8 pcw", q$options$detail)))
  r1 <- genAsk("1")
  expect_setequal(r1$main$stage, c("9 pcw", "12 pcw"))
  expect_false("8 pcw" %in% r1$main$stage)
  expect_equal(unique(r1$main$group), "dorsal thalamus")
  expect_equal(r1$plan$parent, r$plan$id)
  expect_equal(r1$versions$mode, "reused")
  expect_equal(calls, 1L)
  checkFacts(r1)
  # The same conditions after a number, and the wider choice: two labels shown separately.
  genAsk("\u770b TCF7L2 \u5728\u4eba\u8111 12 pcw \u7684\u8868\u8fbe", previous = NULL)
  q2 <- genAsk("1\uff0c\u6392\u9664 8 pcw")
  expect_equal(q2$field, "plan_choice")
  r2 <- genAsk("2")
  expect_setequal(r2$main$stage, c("9 pcw", "12 pcw", "13 pcw", "16 pcw"))
  expect_setequal(unique(r2$main$group), c("dorsal thalamus", "mediodorsal nucleus of thalamus"))
  expect_match(r2$answer$text, "\u80cc\u4fa7\u4e18\u8111\uff1a9 \u5468 620\uff081\uff09\u300112 \u5468 517\uff083\uff09\uff1b\u4e18\u8111\u80cc\u5185\u4fa7\u6838\uff1a13 \u5468 423\uff081\uff09\u300116 \u5468 252\uff083\uff09")
  expect_match(r2$answer$text, "\u4e0d\u80fd\u89c6\u4e3a\u540c\u4e00\u90e8\u4f4d\u7684\u5ef6\u7eed\uff0c\u4e24\u79cd\u6807\u7b7e\u5e94\u5206\u5f00\u6bd4\u8f83")
  checkFacts(r2)
  # Excluding an age alone subtracts it from the current ages.
  r3 <- genAsk("\u6392\u9664 9 pcw")
  expect_setequal(r3$main$stage, c("12 pcw", "13 pcw", "16 pcw"))
  expect_setequal(unique(r3$main$group), c("dorsal thalamus", "mediodorsal nucleus of thalamus"))
  # Dropping a region keeps the other label and the ages.
  r4 <- genAsk("\u4e0d\u8981\u4e18\u8111\u80cc\u5185\u4fa7\u6838")
  expect_equal(unique(r4$main$group), "dorsal thalamus")
  expect_equal(unique(r4$main$stage), "12 pcw")
  expect_match(r4$answer$text, "\u7684 TCF7L2 \u8868\u8fbe\u4e2d\u4f4d\u6570\u4e3a 517 RPKM\uff0c\u6765\u81ea 3 \u540d\u4f9b\u4f53")
  expect_false(grepl("\u6700\u9ad8", r4$answer$text))
  expect_match(askCompose(r4, "en")$text, "median TCF7L2 expression in dorsal thalamus is 517 RPKM from 3 donors")
  checkFacts(r4)
  expect_equal(calls, 2L)
})

test_that("projects are saved on request and resumed after a restart", {
  localEntry()
  local_mocked_bindings(genExpr = function(id, output = "full", ...) if (output == "sources") NULL else entryDev())
  local_mocked_bindings(askIntent = function(question, previous) {
    entryIntent("dev_expression", "TCF7L2", organism = "human", stage = "12 pcw")
  })
  r <- genAsk("Show TCF7L2 in the human brain at 12 pcw")
  expect_match(r$answer$text, "^Among the 3 BrainSpan regions with data at 12 pcw")
  expect_output(genAsk("save as tcf7l2-v1"), "Saved project 'tcf7l2-v1'.*Not saved: the chat and the data tables")
  folder <- file.path(getOption("genekitr.ask_dir"), "tcf7l2-v1")
  expect_true(all(file.exists(file.path(folder, c("project.rds", "plan.json", "script.R", "sources.csv")))))
  expect_false(file.exists(file.path(folder, "history.md")))
  saved <- readRDS(file.path(folder, "project.rds"))
  # By default: the confirmed plan, its sources and the script; no chat and no data tables.
  expect_equal(saved$plan$id, r$plan$id)
  expect_null(saved$history)
  expect_null(saved$result)
  expect_null(saved$pending)
  # The request wording belongs to the chat and is left out, as in plan.json.
  expect_null(saved$plan$question)
  expect_false(any(grepl("Show TCF7L2", unlist(saved), fixed = TRUE)))
  expect_s3_class(saved$sources, "data.frame")
  expect_false(any(vapply(saved, function(v) is.data.frame(v) && "expression" %in% names(v), logical(1))))
  rm(list = ls(askSession), envir = askSession)
  resumed <- NULL
  expect_message(expect_output(resumed <- genAsk("continue where I left off"),
                               "Resumed project 'tcf7l2-v1'.*match the saved fingerprints"),
                 "reading them again from the sources")
  expect_equal(resumed$plan$id, r$plan$id)
  expect_equal(resumed$main, r$main)
  r2 <- genAsk("2")
  expect_equal(r2$plan$slots$tissue$value, "dorsal thalamus")
  expect_null(r2$plan$slots$stages)
  expect_output(genAsk("list projects"), "tcf7l2-v1")
})

test_that("the chat and the data tables are saved only when asked, and an open question survives a restart", {
  localEntry()
  calls <- 0L
  local_mocked_bindings(genExpr = function(id, output = "full", ...) {
    if (output == "sources") return(NULL)
    calls <<- calls + 1L
    entryDev()
  })
  local_mocked_bindings(askIntent = function(question, previous) {
    entryIntent("dev_expression", "TCF7L2", organism = "human", stage = "12 pcw")
  })
  r <- genAsk("\u770b TCF7L2 \u5728\u4eba\u8111 12 pcw \u7684\u8868\u8fbe")
  expect_output(genAsk("\u4fdd\u5b58\u9879\u76ee\uff0c\u5305\u62ec\u804a\u5929\u8bb0\u5f55\u548c\u6570\u636e\u8868\uff0c\u5b58\u4e3a full-v1"), "\u5df2\u4fdd\u5b58\u9879\u76ee\u300cfull-v1\u300d.*\u804a\u5929\u8bb0\u5f55\u3001\u6570\u636e\u8868\u3002")
  folder <- file.path(getOption("genekitr.ask_dir"), "full-v1")
  expect_true(file.exists(file.path(folder, "history.md")))
  saved <- readRDS(file.path(folder, "project.rds"))
  expect_equal(saved$result$main, r$main)
  expect_length(saved$history, 1L)
  expect_equal(saved$plan$question, "\u770b TCF7L2 \u5728\u4eba\u8111 12 pcw \u7684\u8868\u8fbe")
  rm(list = ls(askSession), envir = askSession)
  expect_output(genAsk("\u63a5\u7740\u4e0a\u6b21\u505a"), "\u5df2\u627e\u56de\u9879\u76ee\u300cfull-v1\u300d")
  expect_equal(calls, 1L)
  # Saving again without asking narrows the project and removes the chat file.
  expect_output(genAsk("\u4fdd\u5b58\u9879\u76ee"), "\u804a\u5929\u8bb0\u5f55\u548c\u6570\u636e\u8868\u672a\u4fdd\u5b58")
  expect_false(file.exists(file.path(folder, "history.md")))
  expect_null(readRDS(file.path(folder, "project.rds"))$history)
  expect_output(genAsk("save without the chat, but keep the data tables"), "the data tables\\.")
  saved <- readRDS(file.path(folder, "project.rds"))
  expect_null(saved$history)
  expect_false(is.null(saved$result))
  # An open question is saved without its data and asked again after resuming.
  q <- genAsk("\u90a3\u5c31\u770b\u76f8\u90bb\u51e0\u4e2a\u65f6\u671f\uff0c\u6392\u9664 8 pcw")
  capture.output(genAsk("\u4fdd\u5b58\u9879\u76ee\uff0c\u5b58\u4e3a open-v1"))
  saved <- readRDS(file.path(getOption("genekitr.ask_dir"), "open-v1", "project.rds"))
  expect_s3_class(saved$pending, "gk_question")
  expect_null(saved$pending$state$base_result)
  expect_null(saved$pending$state$question)
  rm(list = ls(askSession), envir = askSession)
  calls <- 0L
  resumed <- NULL
  expect_output(suppressMessages(resumed <- genAsk("\u63a5\u7740\u4e0a\u6b21\u505a")), "\u5df2\u627e\u56de\u9879\u76ee\u300copen-v1\u300d.*\u8981\u5e76\u5217\u67e5\u770b\u4e18\u8111\u80cc\u5185\u4fa7\u6838\u5417")
  expect_equal(calls, 1L)
  expect_s3_class(resumed, "gk_question")
  r2 <- genAsk("2")
  expect_setequal(r2$main$stage, c("9 pcw", "12 pcw", "13 pcw", "16 pcw"))
  expect_equal(r2$versions$mode, "reused")
  expect_equal(r2$plan$parent, r$plan$id)
})

test_that("a gene list lists questions and 'do the first one' runs it", {
  localEntry()
  local_mocked_bindings(
    transId = function(id, ...) data.frame(input_id = id, entrez = seq_along(id)),
    genExpr = function(id, org = "human", output = "full", ...) {
      if (output == "status") return(data.frame(input_id = id, status = "available"))
      if (output == "sources") return(NULL)
      data.frame(gene = rep(id, each = 8), stage = rep(askMouseStages, length(id)),
                 age_days = rep(askStageDays(askMouseStages), length(id)), expression = seq_len(8 * length(id)),
                 region = "r")
    })
  local_mocked_bindings(askIntent = function(question, previous) entryIntent("explore", c("Mbp", "Pdgfra")))
  r <- genAsk("\u6211\u6709 Mbp \u548c Pdgfra\uff0c\u63a5\u4e0b\u6765\u53ef\u4ee5\u505a\u4ec0\u4e48\uff1f")
  expect_length(r$answer$suggestions, 5L)
  expect_match(r$answer$text, "\u505a\u7b2c\u4e00\u4e2a")
  r1 <- genAsk("\u505a\u7b2c\u4e00\u4e2a")
  expect_equal(r1$plan$task, "dev_timeline")
  expect_match(r1$answer$text, "Pdgfra \u5728 P56 \u6700\u9ad8")
  checkFacts(r1)
  expect_message(out <- genAsk("5", previous = r), "\u5c1a\u672a\u63a5\u5165")
  expect_null(out)
})

test_that("cohort ambiguity, a probe-only change and an unsupported condition", {
  localEntry()
  calls <- 0L
  local_mocked_bindings(genMut = function(id, study, expr = NULL, meth = NULL, output = "full", ...) {
    if (identical(output, "probes")) return(entryProbes(id))
    calls <<- calls + 1L
    d <- entryMeth()
    d[, c("gene", "sample", "patient", "sample_type", "status", "expression_CD274", paste0("methylation_", meth))]
  })
  local_mocked_bindings(askIntent = function(question, previous) {
    if (grepl("\u6362", question)) return(entryIntent("refine", change_probe = TRUE))
    if (grepl("\u8111\u8f6c\u79fb", question)) {
      return(entryIntent("meth_rna", "CD274", study = "SKCM", probe = "cg02823866", sample_type = "\u8111\u8f6c\u79fb\u7076"))
    }
    entryIntent("meth_rna", "CD274", study = "\u9ed1\u8272\u7d20\u7624", sample_type = "\u8f6c\u79fb\u7076")
  })
  q <- genAsk("\u5728\u9ed1\u8272\u7d20\u7624\u8f6c\u79fb\u7076\u91cc\u770b CD274 \u7532\u57fa\u5316\u548c RNA \u662f\u5426\u76f8\u5173")
  expect_equal(q$field, "study_code")
  expect_match(q$options$detail[1], "\u76ae\u80a4\u9ed1\u8272\u7d20\u7624")
  q2 <- suppressMessages(genAsk("\u76ae\u80a4\u7684"))
  expect_equal(q2$field, "probe")
  r <- genAsk("1")
  expect_equal(r$plan$slots$sample_type$value, "Metastatic")
  expect_match(r$answer$text, "\u8f6c\u79fb\u7076\u6837\u672c\u4e2d")
  checkFacts(r)
  # One other probe with paired samples in the scope: it is used directly, with its ID and pair count.
  expect_message(r2 <- genAsk("\u53ea\u6362\u63a2\u9488"), "\u5df2\u6362\u7528\u8be5\u6837\u672c\u8303\u56f4\u5185\u552f\u4e00\u6709\u914d\u5bf9\u6837\u672c\u7684\u66ff\u4ee3\u63a2\u9488 cg15837913\uff08TSS1500\uff1b\u914d\u5bf9 \u8f6c\u79fb\u7076 30\uff09")
  expect_s3_class(r2, "gk_result")
  expect_match(r2$plan$notes, "cg15837913\uff08TSS1500\uff1b\u914d\u5bf9 \u8f6c\u79fb\u7076 30\uff09")
  expect_equal(r2$changes$changed, "\u63a2\u9488 cg02823866 \u2192 cg15837913")
  expect_match(r2$changes$text, "\u961f\u5217 SKCM")
  expect_match(r2$changes$text, "\u6837\u672c\u7c7b\u578b \u8f6c\u79fb\u7076")
  expect_equal(r2$plan$slots$sample_type$value, "Metastatic")
  q4 <- suppressMessages(genAsk("SKCM \u8111\u8f6c\u79fb\u7076\u4e2d CD274 cg02823866 \u7532\u57fa\u5316\u4e0e RNA", previous = NULL))
  expect_equal(q4$field, "condition")
  expect_match(q4$text, "\u6ca1\u6709\u8f6c\u79fb\u90e8\u4f4d")
  r3 <- suppressMessages(genAsk("1"))
  expect_match(r3$answer$text, "\u5168\u90e8\u8f6c\u79fb\u7076")
  expect_equal(r3$plan$slots$not_applied$value, "\u8111\u8f6c\u79fb")
})

test_that("previews, local planning and new questions are not mistaken for follow-ups", {
  localEntry()
  calls <- 0L
  model <- 0L
  local_mocked_bindings(genExpr = function(id, output = "full", ...) {
    if (output == "sources") return(NULL)
    calls <<- calls + 1L
    entryDev()
  })
  local_mocked_bindings(askIntent = function(question, previous) {
    model <<- model + 1L
    gene <- if (grepl("SOX2", question)) "SOX2" else "TCF7L2"
    entryIntent("dev_expression", gene, organism = "human", stage = "12 pcw")
  })
  p <- suppressMessages(genAsk("TCF7L2 \u5728\u4eba\u8111 12 pcw", run = FALSE))
  expect_s3_class(p, "gk_plan")
  expect_equal(calls, 0L)
  r <- genAsk("\u8fd0\u884c")
  expect_s3_class(r, "gk_result")
  expect_equal(calls, 1L)
  p2 <- suppressMessages(genAsk("TCF7L2 \u5728\u4eba\u8111 12 pcw", local = TRUE, previous = NULL))
  expect_s3_class(p2, "gk_plan")
  expect_equal(calls, 1L)
  r_sox <- genAsk("\u770b SOX2 \u5728\u6240\u6709\u65f6\u671f\u7684\u8868\u8fbe", previous = r)
  expect_equal(model, 3L)
  expect_equal(r_sox$plan$slots$genes$value, "SOX2")
  fresh <- genAsk("TCF7L2 \u5728\u4eba\u8111 12 pcw", previous = NULL)
  expect_null(fresh$plan$parent)
})

test_that("reply numbers are read in Chinese and English", {
  expect_equal(askPickNumber("\u505a\u7b2c\u4e00\u4e2a"), 1L)
  expect_equal(askPickNumber("\u90a3\u5c31\u7b2c\u4e8c\u4e2a\u5427"), 2L)
  expect_equal(askPickNumber("3"), 3L)
  expect_equal(askPickNumber("do the first one"), 1L)
  expect_equal(askPickNumber("second"), 2L)
  expect_true(is.na(askPickNumber("TCF7L2 at 12 pcw")))
  expect_equal(askCommand("\u63a5\u7740\u4e0a\u6b21\u505a"), "resume")
  expect_equal(askCommand("save as v1"), "save")
  expect_equal(askCommand("\u8fd0\u884c"), "run")
  expect_equal(askCommand("\u770b TCF7L2 \u5728\u4eba\u8111\u7684\u8868\u8fbe"), "")
})

test_that("'all ages' clears an earlier age filter and saving keeps the resumed project name", {
  localEntry()
  local_mocked_bindings(genExpr = function(id, output = "full", ...) if (output == "sources") NULL else entryDev())
  local_mocked_bindings(askIntent = function(question, previous) {
    if (!is.null(previous)) return(entryIntent("refine", region = "dorsal thalamus"))
    entryIntent("dev_expression", "TCF7L2", organism = "human", stage = "12 pcw")
  })
  expect_true(askAllAges("看背侧丘脑在所有年龄的表达"))
  expect_true(askAllAges("TCF7L2 across all ages"))
  expect_false(askAllAges("TCF7L2 at 12 pcw"))
  genAsk("TCF7L2 at 12 pcw in the human brain")
  capture.output(genAsk("save as p1"))
  rm(list = ls(askSession), envir = askSession)
  expect_output(suppressMessages(genAsk("continue where I left off")), "Among the 3 BrainSpan regions")
  r <- genAsk("dorsal thalamus across all ages")
  expect_null(r$plan$slots$stages)
  expect_equal(r$plan$slots$tissue$value, "dorsal thalamus")
  expect_output(genAsk("save"), "Saved project 'p1'")
  expect_equal(askProjects(), "p1")
})

test_that("a follow-up without genes changes the current plan, and one that changes nothing keeps the result", {
  localEntry()
  calls <- 0L
  local_mocked_bindings(genExpr = function(id, output = "full", ...) {
    if (output == "sources") return(NULL)
    calls <<- calls + 1L
    entryDev()
  })
  local_mocked_bindings(askIntent = function(question, previous) {
    if (!is.null(previous)) return(entryIntent("explore"))
    entryIntent("dev_expression", "TCF7L2", organism = "human", stage = "12 pcw")
  })
  r <- genAsk("TCF7L2 at 12 pcw in the human brain")
  out <- NULL
  expect_message(capture.output(out <- genAsk("and give me a p value too")), "Nothing in this request changes")
  expect_identical(out$plan$id, r$plan$id)
  expect_equal(calls, 1L)
  r2 <- genAsk("same thing across all ages")
  expect_null(r2$plan$slots$stages)
  expect_equal(r2$plan$slots$genes$value, "TCF7L2")
})

test_that("'only the largest group with a P value' is read from a grouped result", {
  localEntry()
  local_mocked_bindings(genMut = function(id, study, expr = NULL, meth = NULL, output = "full", ...) {
    if (identical(output, "probes")) return(entryProbes(id))
    d <- entryMeth()
    d[, c("gene", "sample", "patient", "sample_type", "status", "expression_CD274", paste0("methylation_", meth))]
  })
  local_mocked_bindings(askIntent = function(question, previous) {
    entryIntent("meth_rna", "CD274", study = "SKCM", probe = "cg02823866")
  })
  r <- suppressMessages(genAsk("SKCM 中 CD274 cg02823866 甲基化与 RNA"))
  expect_equal(nrow(r$main$summary), 2L)
  r2 <- suppressMessages(genAsk("只看最大的一组并给 P 值"))
  expect_equal(r2$plan$slots$sample_type$value, "Metastatic")
  expect_true(is.finite(r2$main$summary$p))
  checkFacts(r2)
})

test_that("the printed answer points at a data frame", {
  localEntry()
  local_mocked_bindings(genMut = function(id, study, expr = NULL, meth = NULL, output = "full", ...) {
    if (identical(output, "probes")) return(entryProbes(id))
    d <- entryMeth()
    d[, c("gene", "sample", "patient", "sample_type", "status", "expression_CD274", paste0("methylation_", meth))]
  })
  local_mocked_bindings(askIntent = function(question, previous) entryIntent("meth_rna", "CD274", study = "SKCM", probe = "cg02823866"))
  r <- suppressMessages(genAsk("CD274 cg02823866 methylation and RNA in SKCM"))
  expect_output(print(r), "Main table x\\$main\\$summary \\(2 rows\\)")
  expect_s3_class(r$main$summary, "data.frame")
})

test_that("regions written by name, abbreviation, in Chinese or with a shared ending are read as written", {
  m <- askRegionMentions("FOXG1 \u5728\u6d77\u9a6c\u548c\u674f\u4ec1\u6838\u4e2d")
  expect_setequal(m$label, c("hippocampus (hippocampal formation)", "amygdaloid complex"))
  m <- askRegionMentions("compare DFC with V1C")
  expect_setequal(m$label, c("dorsolateral prefrontal cortex", "primary visual cortex (striate cortex, area V1/17)"))
  m <- askRegionMentions("lateral and medial ganglionic eminence")
  expect_setequal(m$label, c("lateral ganglionic eminence", "medial ganglionic eminence"))
  m <- askRegionMentions("\u80cc\u5916\u4fa7\u548c\u8179\u5916\u4fa7\u524d\u989d\u53f6\u76ae\u5c42")
  expect_setequal(m$label, c("dorsolateral prefrontal cortex", "ventrolateral prefrontal cortex"))
  m <- askRegionMentions("every region except the striatum")
  expect_equal(m$label, "striatum")
  expect_true(m$negated)
  m <- askRegionMentions("all regions, but drop the amygdala")
  expect_true(m$negated)
  expect_equal(nrow(askRegionMentions("TCF7L2 in the human brain")), 0L)
})

test_that("age phrases: from birth, between, several ages joined by a conjunction, and strict 'before'", {
  stages <- unique(askBrainSpanCoverage()$stage)
  expect_equal(askStagePhrase("\u770b\u51fa\u751f\u5230 3 \u5c81"), "\u51fa\u751f\u5230 3 \u5c81")
  r <- askResolveStage("\u51fa\u751f\u5230 3 \u5c81", "human", stages)
  expect_setequal(r$stages, c("4 mos", "10 mos", "1 yrs", "2 yrs", "3 yrs"))
  r <- askResolveStage(askStagePhrase("between 13 years and 19 years"), "human", stages)
  expect_setequal(r$stages, c("13 yrs", "15 yrs", "18 yrs", "19 yrs"))
  expect_false("21 pcw" %in% askResolveStage("before 21 pcw", "human", stages)$stages)
  expect_equal(askStagePhrase("Sox10 at E15.5 and P14"), "E15.5 + P14")
  expect_setequal(askResolveStage("E15.5 + P14", "mouse", askMouseStages)$stages, c("E15.5", "P14"))
  expect_equal(askStagePhrase("\u6210\u4eba\u5927\u8111 12 pcw"), "12 pcw")
})

test_that("written regions and exclusions reach the plan, and a successor label is offered once", {
  withr::local_options(genekitr.ask_run = FALSE, genekitr.ask_session = FALSE, genekitr.ask_lang = "en")
  local_mocked_bindings(askIntent = function(question, previous) {
    entryIntent("dev_expression", "SOX2", organism = "human", region = "", stage = "")
  })
  p <- suppressMessages(genAsk("SOX2 in the lateral and medial ganglionic eminence"))
  expect_setequal(p$slots$tissue$value, c("lateral ganglionic eminence", "medial ganglionic eminence"))
  p <- suppressMessages(genAsk("SOX2 in adults, every region except the striatum"))
  expect_equal(p$slots$exclude_tissue$value, "striatum")
  expect_null(p$slots$tissue)
  q <- suppressMessages(genAsk("SOX2 in the dorsal thalamus across all ages"))
  expect_s3_class(q, "gk_question")
  expect_equal(q$field, "tissue")
  expect_equal(q$options$value[[2]], c("dorsal thalamus", "mediodorsal nucleus of thalamus"))
  p <- suppressMessages(genAsk("SOX2 in the dorsal thalamus at 12 pcw"))
  expect_equal(p$slots$tissue$value, "dorsal thalamus")
})

test_that("cohort full names, sample-type phrases and cohorts without probes", {
  withr::local_options(genekitr.ask_run = FALSE, genekitr.ask_session = FALSE, genekitr.ask_lang = "en")
  local_mocked_bindings(genMut = function(id, study, output = "full", ...) {
    if (study == "BRCA") return(entryProbes(id)[0, ])
    entryProbes(id)
  })
  local_mocked_bindings(askIntent = function(question, previous) {
    entryIntent("meth_rna", "MLH1", study = "TCGA kidney clear cell carcinoma", other_condition = "\u53bb\u6389\u764c\u65c1\u6b63\u5e38\u7ec4\u7ec7")
  })
  q <- suppressMessages(genAsk("MLH1 methylation and RNA in TCGA kidney clear cell carcinoma, \u53bb\u6389\u764c\u65c1\u6b63\u5e38\u7ec4\u7ec7"))
  expect_equal(q$field, "probe")
  expect_equal(q$state$intent$study_code, "KIRC")
  expect_false(any(grepl("\u764c\u65c1", q$state$conditions)))
  local_mocked_bindings(askIntent = function(question, previous) entryIntent("meth_rna", "ESR1", study = "BRCA"))
  out <- NULL
  expect_message(out <- genAsk("ESR1 methylation and RNA in BRCA"), "no probe annotated to ESR1")
  local_mocked_bindings(genMut = function(...) stop("The study has no supported sample-level HM450 methylation profile.", call. = FALSE))
  expect_message(out <- genAsk("ESR1 methylation and RNA in BRCA"), "cannot be paired for this cohort yet")
  expect_null(out)
  expect_null(out)
})

test_that("exclusions written after the term, open-ended ages, and lists after 'except'", {
  stages <- unique(askBrainSpanCoverage()$stage)
  p <- askStagePhrase("Sox2 \u51fa\u751f\u540e\u7684\u5404\u65f6\u95f4\u70b9\uff08P14 \u9664\u5916\uff09")
  expect_setequal(askResolveStage(p, "mouse", askMouseStages)$stages, c("P4", "P28", "P56"))
  expect_setequal(askResolveStage(askStagePhrase("\u51fa\u751f\u5230 3 \u5c81\u4e4b\u524d"), "human", stages)$stages, c("4 mos", "10 mos", "1 yrs", "2 yrs"))
  r <- askResolveStage(askStagePhrase("from 21 years onward"), "human", stages)
  expect_true(all(grepl("yrs$", r$stages)) && min(askStageDays(r$stages)) == askStageDays("21 yrs"))
  m <- askRegionMentions("all regions except the striatum and the hippocampus")
  expect_true(all(m$negated))
  expect_true(askNegated("\u5404\u8111\u533a\uff0c\u7eb9\u72b6\u4f53\u7684\u6837\u672c\u4e0d\u8981", "\u7eb9\u72b6\u4f53"))
  expect_equal(askNamedCohorts("\u7532\u72b6\u817a\u764c\u4e2d"), "THCA")
  expect_equal(askNamedCohorts("in pancreatic adenocarcinoma"), "PAAD")
  expect_length(askNamedCohorts("\u9ed1\u8272\u7d20\u7624"), 0L)
})

test_that("a gene list with a brain age runs expression; with a cohort, the TCGA question comes first", {
  withr::local_options(genekitr.ask_run = FALSE, genekitr.ask_session = FALSE, genekitr.ask_lang = "en")
  local_mocked_bindings(askIntent = function(question, previous) entryIntent("explore", c("SOX2", "PAX6")))
  p <- suppressMessages(genAsk("I have SOX2 and PAX6; what next for them in the hippocampus at 16 pcw?"))
  expect_s3_class(p, "gk_plan")
  expect_equal(p$task, "dev_expression")
  expect_equal(p$slots$tissue$value, "hippocampus (hippocampal formation)")
  expect_equal(p$slots$stages$value, "16 pcw")
  local_mocked_bindings(
    transId = function(id, ...) data.frame(input_id = id, entrez = seq_along(id)),
    genExpr = function(id, output = "full", ...) {
      if (output == "status") return(data.frame(input_id = id, status = "available"))
      NULL
    },
    genMut = function(id, study, output = "full", ...) entryProbes(id))
  withr::local_options(genekitr.ask_run = TRUE, genekitr.ask_session = TRUE)
  rm(list = ls(askSession), envir = askSession)
  withr::defer(rm(list = ls(askSession), envir = askSession))
  r <- genAsk("I have SOX2 and PAX6; what should I run next in pancreatic adenocarcinoma?")
  expect_equal(r$plan$slots$study$value, "PAAD")
  expect_match(r$answer$suggestions[[1]]$label, "TCGA PAAD")
  q <- suppressMessages(genAsk("1"))
  expect_s3_class(q, "gk_question")
  expect_equal(q$field, "probe")
  expect_equal(q$state$intent$study_code, "PAAD")
})

test_that("bounded, hyphenated, negated and narrowed age phrases", {
  stages <- unique(askBrainSpanCoverage()$stage)
  read <- function(q, org = "human", catalog = stages) askResolveStage(askStagePhrase(q), org, catalog)$stages
  expect_setequal(read("21 pcw \u53ca\u4ee5\u540e\u7684\u4ea7\u524d\u671f"), c("21 pcw", "24 pcw", "25 pcw", "26 pcw", "35 pcw", "37 pcw"))
  expect_setequal(read("after E13.5", "mouse", askMouseStages), c("E15.5", "E18.5", "P4", "P14", "P28", "P56"))
  expect_setequal(read("E13.5 or later", "mouse", askMouseStages), c("E13.5", "E15.5", "E18.5", "P4", "P14", "P28", "P56"))
  expect_setequal(read("up to 2 years, prenatal samples not included"), c("4 mos", "10 mos", "1 yrs", "2 yrs"))
  expect_setequal(read("in 21- to 30-year-olds"), c("21 yrs", "23 yrs", "30 yrs"))
  expect_setequal(read("all stages apart from E11.5 and P4", "mouse", askMouseStages),
                  c("E13.5", "E15.5", "E18.5", "P14", "P28", "P56"))
  expect_true(askNegated("and don't use the metastatic samples", "metastatic"))
  expect_equal(askRegionMentions("\u989e\u4e0a\u56de")$label, "posterior (caudal) superior temporal cortex (area 22c)")
  expect_equal(askRegionMentions("in the motor cortex")$label, "primary motor cortex (area M1, area 4)")
  expect_equal(askRegionMentions("in the primary motor cortex")$label, "primary motor cortex (area M1, area 4)")
  expect_equal(askNamedCohorts("\u4e73\u5934\u72b6\u80be\u7ec6\u80de\u764c"), "KIRP")
})

test_that("patient descriptions are conditions, and brain age words are not extra conditions", {
  withr::local_options(genekitr.ask_run = FALSE, genekitr.ask_session = FALSE, genekitr.ask_lang = "en")
  local_mocked_bindings(genMut = function(id, study, output = "full", ...) entryProbes(id))
  local_mocked_bindings(askIntent = function(question, previous) {
    entryIntent("meth_rna", "CD274", study = "SKCM", sample_type = "patients treated with ipilimumab")
  })
  q <- suppressMessages(genAsk("CD274 methylation and RNA in SKCM, patients treated with ipilimumab"))
  expect_equal(q$field, "condition")
  local_mocked_bindings(askIntent = function(question, previous) {
    entryIntent("dev_expression", "SOX2", organism = "human", other_condition = "21- to 30-year-olds")
  })
  p <- suppressMessages(genAsk("SOX2 across regions in 21- to 30-year-olds"))
  expect_s3_class(p, "gk_plan")
  expect_setequal(p$slots$stages$value, c("21 yrs", "23 yrs", "30 yrs"))
})

test_that("R's reading of ages wins over a partial model copy", {
  withr::local_options(genekitr.ask_run = FALSE, genekitr.ask_session = FALSE, genekitr.ask_lang = "en")
  local_mocked_bindings(askIntent = function(question, previous) {
    entryIntent("dev_expression", "Sox2", organism = "mouse", stage = "P14 excluded")
  })
  p <- suppressMessages(genAsk("Mouse Sox2 at postnatal ages, P14 excluded"))
  expect_setequal(p$slots$stages$value, c("P4", "P28", "P56"))
})

test_that("mouse age ranges are read as ranges", {
  read <- function(q) askResolveStage(askStagePhrase(q), "mouse", askMouseStages)$stages
  expect_setequal(read("Mouse Olig2 在 E13.5 到 P14 之间"), c("E13.5", "E15.5", "E18.5", "P4", "P14"))
  expect_setequal(read("Olig2 from E15.5 to P4"), c("E15.5", "E18.5", "P4"))
})

test_that("picking a next step can swap or drop genes, by number or in words", {
  localEntry()
  read <- list()
  human <- function(id) {
    d <- entryDev()
    do.call(rbind, lapply(id, function(g) transform(d, gene = g)))
  }
  local_mocked_bindings(
    transId = function(id, ...) data.frame(input_id = id, entrez = seq_along(id)),
    genExpr = function(id, org = "human", output = "full", ...) {
      if (output == "status") return(data.frame(input_id = id, status = "available"))
      if (output == "sources") return(NULL)
      read[[length(read) + 1L]] <<- list(id = id, org = org)
      if (org == "human") return(human(id))
      data.frame(gene = rep(id, each = 8), stage = rep(askMouseStages, length(id)),
                 age_days = rep(askStageDays(askMouseStages), length(id)), expression = seq_len(8 * length(id)),
                 region = "r")
    })
  local_mocked_bindings(askIntent = function(question, previous) {
    if (grepl("E15.5", question)) return(entryIntent("dev_expression", c("Tcf7l2", "Mbp"), organism = "mouse", stage = "E15.5"))
    if (grepl("P4", question)) return(entryIntent("dev_expression", "Pdgfra", organism = "mouse", stage = "P4"))
    if (grepl("Mbp", question)) return(entryIntent("explore", c("Mbp", "Pdgfra", "Tcf7l2")))
    entryIntent("dev_expression", "PDGFRA", organism = "human", stage = "12 pcw")
  })
  # Swap by number: "2，但基因换成 TCF7L2" keeps the region of next step 2 and changes the gene.
  r <- genAsk("PDGFRA 在 12 pcw 人脑里哪个脑区表达最高？")
  expect_match(r$answer$suggestions[[2]]$label, "全部时期")
  r2 <- genAsk("2，但基因换成 TCF7L2")
  expect_equal(r2$plan$slots$genes$value, "TCF7L2")
  expect_equal(unique(r2$main$gene), "TCF7L2")
  expect_equal(r2$plan$slots$tissue$value, r$plan$slots$tissue$value %||% r$main$group[which.max(r$main$expression)])
  expect_null(r2$plan$slots$stages)
  expect_equal(r2$plan$parent, r$plan$id)
  expect_equal(read[[length(read)]]$id, "TCF7L2")
  expect_match(r2$changes$text, "PDGFRA → TCF7L2")
  # Drop in words from a gene list: the mouse timeline without Mbp.
  g <- genAsk("我有 Mbp、Pdgfra、Tcf7l2 三个基因，接下来可以做什么？", previous = NULL)
  t1 <- genAsk("看小鼠脑发育时间线那个，不过去掉 Mbp")
  expect_equal(t1$plan$task, "dev_timeline")
  expect_equal(t1$plan$slots$genes$value, c("Pdgfra", "Tcf7l2"))
  expect_setequal(unique(t1$main$gene), c("Pdgfra", "Tcf7l2"))
  # Drop by an English ordinal from the human counterparts.
  genAsk("I have Mbp, Pdgfra and Tcf7l2. What next?", previous = NULL)
  t3 <- genAsk("Option 3, but leave out MBP")
  expect_equal(t3$plan$slots$org$value, "human")
  expect_equal(t3$plan$slots$genes$value, c("PDGFRA", "TCF7L2"))
  # Drop by number from a mouse result, and swap in words.
  m <- genAsk("Tcf7l2 and Mbp in the developing mouse brain at E15.5", previous = NULL)
  expect_match(m$answer$suggestions[[2]]$label, "all mouse ages")
  m2 <- genAsk("2, but drop Mbp")
  expect_equal(m2$plan$task, "dev_timeline")
  expect_equal(m2$plan$slots$genes$value, "Tcf7l2")
  expect_null(m2$plan$slots$stages)
  p <- genAsk("How is Pdgfra expressed in the mouse brain at P4?", previous = NULL)
  p2 <- genAsk("Let's see all the mouse ages, but for Mbp instead of Pdgfra")
  expect_equal(p2$plan$slots$genes$value, "Mbp")
  expect_null(p2$plan$slots$stages)
  expect_equal(p2$plan$parent, p$plan$id)
})

test_that("a cell type is offered as region-level expression before anything runs", {
  localEntry()
  calls <- 0L
  local_mocked_bindings(genExpr = function(id, output = "full", ...) {
    if (output == "sources") return(NULL)
    calls <<- calls + 1L
    transform(entryDev(), stage = "21 pcw")
  })
  intent <- NULL
  local_mocked_bindings(askIntent = function(question, previous) intent)
  # The model copied the cell type into the region field, or left it out: both ask first.
  for (region in c("少突胶质细胞", "")) {
    intent <- entryIntent("dev_expression", "MBP", organism = "human", stage = "21 pcw", region = region)
    q <- genAsk("看一下 MBP 在 21 pcw 人脑少突胶质细胞里的表达", previous = NULL)
    expect_s3_class(q, "gk_question")
    expect_equal(q$field, "condition")
    expect_match(q$text, "少突胶质细胞")
    expect_match(q$text, "脑区级")
    expect_equal(q$options$label[1], "改查脑区级表达（不区分细胞类型）")
    expect_equal(calls, 0L)
  }
  r <- genAsk("继续，不区分细胞类型")
  expect_s3_class(r, "gk_result")
  expect_equal(r$plan$slots$not_applied$value, "少突胶质细胞")
  expect_null(r$plan$slots$tissue)
  expect_equal(unique(r$main$stage), "21 pcw")
  expect_equal(calls, 1L)
  # Declining in words stops without reading data.
  intent <- entryIntent("dev_expression", "TCF7L2", organism = "human", stage = "12 pcw")
  q <- genAsk("TCF7L2 in neurons of the human brain at 12 pcw", previous = NULL)
  expect_equal(q$field, "condition")
  expect_match(q$text, "region-level")
  expect_null(genAsk("No, stop there."))
  intent <- entryIntent("dev_expression", "MBP", organism = "human", stage = "21 pcw")
  genAsk("看一下 MBP 在 21 pcw 人脑少突胶质细胞里的表达", previous = NULL)
  expect_null(genAsk("那算了，先不分析了"))
  expect_equal(calls, 1L)
})

test_that("a negated or unclear reply to a confirmation question never runs", {
  localEntry()
  reads <- 0L
  local_mocked_bindings(genExpr = function(id, output = "full", ...) {
    if (output == "sources") return(NULL)
    reads <<- reads + 1L
    transform(entryDev(), stage = "21 pcw")
  })
  intent <- NULL
  local_mocked_bindings(askIntent = function(question, previous) intent)
  ask_zh <- function() {
    intent <<- entryIntent("dev_expression", "MBP", organism = "human", stage = "21 pcw")
    genAsk("看一下 MBP 在 21 pcw 人脑少突胶质细胞里的表达", previous = NULL)
  }
  ask_en <- function() {
    intent <<- entryIntent("dev_expression", "TCF7L2", organism = "human", stage = "21 pcw")
    genAsk("TCF7L2 in neurons of the human brain at 21 pcw", previous = NULL)
  }
  # Chinese: a negated "continue" stops; nothing is read.
  for (reply in c("不继续", "不要再做了", "不用继续了", "不行")) {
    ask_zh()
    expect_message(out <- genAsk(reply), "已停止", info = reply)
    expect_null(out)
  }
  # English: the same.
  for (reply in c("Don't continue", "Do not proceed", "don't go ahead with it")) {
    ask_en()
    expect_message(out <- genAsk(reply), "Stopped", info = reply)
    expect_null(out)
  }
  expect_equal(reads, 0L)
  # Unclear replies keep the question open; nothing runs until the user decides.
  q <- ask_zh()
  for (reply in c("嗯，再想想", "继续吧，算了还是停止")) {
    expect_message(kept <- genAsk(reply), "没能确定是继续还是停止", info = reply)
    expect_s3_class(kept, "gk_question")
    expect_equal(kept$field, "condition")
    expect_equal(kept$text, q$text)
  }
  ask_en()
  expect_message(kept <- genAsk("maybe"), "not clear whether to continue or stop")
  expect_equal(kept$field, "condition")
  expect_equal(reads, 0L)
  # After an unclear reply, a number still answers the kept question.
  expect_message(out <- genAsk("2"), "Stopped")
  expect_null(out)
  expect_equal(reads, 0L)
  # "继续，不区分细胞类型" runs region-level and states the condition that was not applied.
  ask_zh()
  r <- genAsk("继续，不区分细胞类型")
  expect_s3_class(r, "gk_result")
  expect_equal(r$plan$slots$not_applied$value, "少突胶质细胞")
  expect_match(r$answer$text, paste0("^未应用的条件：「少突胶质细胞」。",
                                     "数据只有脑区级"))
  expect_equal(reads, 1L)
  checkFacts(r)
  ask_en()
  r2 <- genAsk("Don't filter by cell type, continue")
  expect_equal(r2$plan$slots$not_applied$value, "neurons")
  expect_match(r2$answer$text, "^Not applied: 'neurons'\\. The data give region-level")
  expect_equal(reads, 2L)
})

test_that("continue-or-stop replies are read in Chinese and English", {
  stop_replies <- c("不继续", "Don't continue", "那算了，先不分析了", "No, stop there.",
                    "不要再做了", "do not proceed", "停止", "cancel")
  go_replies <- c("继续，不区分细胞类型", "不按突变筛了，继续算",
                  "Go ahead without the site restriction", "Don't filter by cell type, continue", "Yes",
                  "不加这个条件继续")
  unclear <- c("嗯，再想想", "maybe", "继续吧，算了还是停止", "No, continue")
  for (x in stop_replies) expect_equal(askConfirmReply(x), "stop", info = x)
  for (x in go_replies) expect_equal(askConfirmReply(x), "continue", info = x)
  for (x in unclear) expect_true(is.na(askConfirmReply(x)), info = x)
})


test_that("an age or region answered in words updates the current plan and keeps its genes", {
  localEntry()
  model_calls <- 0L
  reads <- 0L
  local_mocked_bindings(genExpr = function(id, output = "full", ...) {
    if (output == "sources") return(NULL)
    reads <<- reads + 1L
    data.frame(gene = id,
               group = c("striatum", "cerebellar cortex", "striatum", "orbital frontal cortex", "orbital frontal cortex",
                         "orbital frontal cortex", "striatum"),
               stage = c("4 yrs", "4 yrs", "8 yrs", "13 pcw", "16 pcw", "17 pcw", "13 pcw"),
               expression = c(10, 20, 30, 4, 5, 6, 7), q25 = NA, q75 = NA, n = 2, donors = 2L, stringsAsFactors = FALSE)
  })
  intent <- NULL
  local_mocked_bindings(askIntent = function(question, previous) {
    model_calls <<- model_calls + 1L
    if (!is.null(previous)) return(entryIntent("refine"))
    intent
  })
  # Chinese: an age with no catalog match is asked; "4 \u5c81" answers it, "\u518d\u52a0\u4e0a 8 \u5c81" adds to it.
  intent <- entryIntent("dev_expression", "MBP", organism = "human", stage = "5 \u5c81")
  q <- genAsk("MBP \u5728 5 \u5c81\u513f\u7ae5\u5927\u8111\u5404\u8111\u533a\u7684\u8868\u8fbe")
  expect_equal(q$field, "stage_filter")
  r <- genAsk("4 \u5c81")
  expect_equal(model_calls, 1L)
  expect_equal(r$plan$slots$genes$value, "MBP")
  expect_equal(unique(r$main$stage), "4 yrs")
  expect_setequal(r$main$group, c("striatum", "cerebellar cortex"))
  r2 <- genAsk("\u518d\u52a0\u4e0a 8 \u5c81")
  expect_equal(r2$plan$slots$genes$value, "MBP")
  expect_setequal(r2$plan$slots$stages$value, c("4 yrs", "8 yrs"))
  expect_setequal(unique(r2$main$stage), c("4 yrs", "8 yrs"))
  expect_equal(r2$versions$mode, "reused")
  # A region not in BrainSpan is asked; "\u6539\u7528\u7736\u989d\u76ae\u5c42" answers it, keeping the gene and the age.
  intent <- entryIntent("dev_expression", "TCF7L2", organism = "human", stage = "13 pcw", region = "\u8111\u5c9b")
  q <- genAsk("TCF7L2 \u5728\u4eba\u8111\u5c9b\u76ae\u5c42 13 pcw \u7684\u8868\u8fbe", previous = NULL)
  expect_equal(q$field, "tissue")
  calls_before <- model_calls
  r <- genAsk("\u6539\u7528\u7736\u989d\u76ae\u5c42")
  expect_equal(model_calls, calls_before)
  expect_equal(r$plan$slots$genes$value, "TCF7L2")
  expect_equal(r$plan$slots$tissue$value, "orbital frontal cortex")
  expect_equal(unique(r$main$stage), "13 pcw")
  expect_equal(unique(r$main$group), "orbital frontal cortex")
  # English: the same, and "Add 16 and 17 pcw" adds both ages.
  intent <- entryIntent("dev_expression", "TCF7L2", organism = "human", stage = "13 pcw", region = "insular cortex")
  q <- genAsk("TCF7L2 in the human insular cortex at 13 pcw", previous = NULL)
  expect_equal(q$field, "tissue")
  r <- genAsk("Use the orbital frontal cortex instead")
  expect_equal(r$plan$slots$tissue$value, "orbital frontal cortex")
  expect_equal(unique(r$main$stage), "13 pcw")
  r2 <- genAsk("Add 16 and 17 pcw")
  expect_equal(r2$plan$slots$genes$value, "TCF7L2")
  expect_equal(unique(r2$main$group), "orbital frontal cortex")
  expect_setequal(unique(r2$main$stage), c("13 pcw", "16 pcw", "17 pcw"))
  expect_equal(askStagePhrase("Add 16 and 17 pcw"), "16 pcw + 17 pcw")
  expect_equal(askStagePhrase("12\u300116 \u548c 17 pcw"), "12 pcw + 16 pcw + 17 pcw")
})

methProbes3 <- function(primary_third = 0) {
  data.frame(gene = "CD274", probe = rep(c("cg02823866", "cg15837913", "cg19724470"), each = 2),
             region = rep(c("TSS200", "TSS1500", "Body"), each = 2),
             sample_type = rep(c("Metastatic", "Primary Solid Tumor"), 3), total = c(30, 10),
             methylation_n = c(30, 10), paired_n = c(30, 10, 30, 10, 30, primary_third))
}

test_that("a gene named in words answers the one-gene question and keeps the cohort", {
  localEntry()
  local_mocked_bindings(genMut = function(id, study, expr = NULL, meth = NULL, output = "full", ...) {
    if (identical(output, "probes")) return(entryProbes(id))
    d <- entryMeth()
    d[, c("gene", "sample", "patient", "sample_type", "status", "expression_CD274", paste0("methylation_", meth))]
  })
  local_mocked_bindings(askIntent = function(question, previous) {
    entryIntent("meth_rna", c("CD274", "PDCD1LG2"), study = "TCGA SKCM")
  })
  for (reply in c("Just CD274", "\u53ea\u8981 CD274", "cd274 please")) {
    q <- genAsk("Is methylation correlated with expression for CD274 and PDCD1LG2 in TCGA SKCM?", previous = NULL)
    expect_equal(q$field, "genes_one")
    q2 <- suppressMessages(genAsk(reply))
    expect_equal(q2$field, "probe", info = reply)
    expect_equal(q2$state$intent$genes, "CD274")
    expect_equal(q2$state$intent$study_code, "SKCM")
  }
  r <- genAsk("cg02823866")
  expect_equal(r$plan$slots$genes$value, "CD274")
  expect_equal(r$plan$slots$study$value, "SKCM")
  expect_equal(r$plan$slots$probe$value, "cg02823866")
  # A gene that is not one of the options stays an unmatched reply, not a silent pick.
  q <- genAsk("Is methylation correlated with expression for CD274 and PDCD1LG2 in TCGA SKCM?", previous = NULL)
  expect_message(kept <- genAsk("CD27", previous = q), "option numbers")
  expect_equal(kept$field, "genes_one")
})

test_that("a probe switch applies the written sample scope first, then checks the usable probes", {
  localEntry()
  probes <- entryProbes
  local_mocked_bindings(genMut = function(id, study, expr = NULL, meth = NULL, output = "full", ...) {
    if (identical(output, "probes")) return(probes(id))
    d <- entryMeth()
    d[, c("gene", "sample", "patient", "sample_type", "status", "expression_CD274", paste0("methylation_", meth))]
  })
  sample <- ""
  local_mocked_bindings(askIntent = function(question, previous) {
    entryIntent("meth_rna", "CD274", study = "SKCM", probe = "cg02823866", sample_type = sample)
  })
  start <- function(text, s = "") {
    sample <<- s
    suppressMessages(genAsk(text, previous = NULL))
  }
  # Chinese: one usable alternative is used directly, with its ID and pair count in the scope.
  r <- start("SKCM \u4e2d CD274 cg02823866 \u7532\u57fa\u5316\u4e0e RNA \u7684\u76f8\u5173")
  expect_match(r$answer$suggestions[[1]]$label, "\u63a2\u9488")
  expect_message(r2 <- genAsk("\u6362\u4e2a\u63a2\u9488\uff0c\u53ea\u770b\u539f\u53d1\u7076"), "cg15837913\uff08TSS1500\uff1b\u914d\u5bf9 \u539f\u53d1\u7076 10\uff09")
  expect_equal(r2$plan$slots$probe$value, "cg15837913")
  expect_equal(r2$plan$slots$sample_type$value, "Primary Solid Tumor")
  expect_equal(unique(r2$tables$s2$sample_type), "Primary Solid Tumor")
  expect_match(r2$plan$notes, "\u552f\u4e00\u6709\u914d\u5bf9\u6837\u672c\u7684\u66ff\u4ee3\u63a2\u9488 cg15837913")
  # English, by number.
  r <- start("CD274 cg02823866 methylation and RNA in SKCM")
  expect_message(r2 <- genAsk("1, but only the primary tumours"), "cg15837913 \\(TSS1500; paired Primary Solid Tumor 10\\)")
  expect_equal(r2$plan$slots$sample_type$value, "Primary Solid Tumor")
  # Widening in words: the earlier metastatic scope plus primary tumours is the whole cohort.
  r <- start("CD274 methylation (cg02823866) versus mRNA in SKCM, metastatic samples only", "metastatic")
  expect_equal(r$plan$slots$sample_type$value, "Metastatic")
  r2 <- suppressMessages(genAsk("Switch to the other probe, and this time include the primary tumors as well"))
  expect_equal(r2$plan$slots$probe$value, "cg15837913")
  expect_null(r2$plan$slots$sample_type)
  expect_null(r2$plan$slots$exclude_sample_type)
  expect_setequal(r2$main$summary$group, c("Metastatic", "Primary Solid Tumor"))
  # A probe without primary pairs is left out: still one usable alternative.
  probes <- function(id) methProbes3(primary_third = 0)
  r <- start("SKCM \u4e2d CD274 cg02823866 \u7532\u57fa\u5316\u4e0e RNA \u7684\u76f8\u5173")
  expect_message(r2 <- genAsk("\u6362\u4e2a\u63a2\u9488\uff0c\u53ea\u770b\u539f\u53d1\u7076"), "cg15837913")
  expect_equal(r2$plan$slots$probe$value, "cg15837913")
  # Two usable alternatives: only the probe is asked, already within the primary scope.
  probes <- function(id) methProbes3(primary_third = 6)
  r <- start("SKCM \u4e2d CD274 cg02823866 \u7532\u57fa\u5316\u4e0e RNA \u7684\u76f8\u5173")
  q <- suppressMessages(genAsk("\u6362\u4e2a\u63a2\u9488\uff0c\u53ea\u770b\u539f\u53d1\u7076"))
  expect_s3_class(q, "gk_question")
  expect_equal(q$field, "probe")
  expect_setequal(q$options$label, c("cg15837913", "cg19724470"))
  expect_match(q$options$detail[q$options$label == "cg19724470"], "\u539f\u53d1\u7076 6")
  expect_false(any(grepl("\u8f6c\u79fb\u7076", q$options$detail)))
  r2 <- genAsk("cg19724470", run = FALSE)
  expect_equal(r2$slots$probe$value, "cg19724470")
  expect_equal(r2$slots$sample_type$value, "Primary Solid Tumor")
})

test_that("written ages in a list and values kept from the plan are not reported as ignored", {
  intent <- askGroundContext(list(task = "refine", stage = "16 pcw", region = "unknown"), "Add 16 and 17 pcw", "en")
  expect_equal(intent$stage, "16 pcw + 17 pcw")
  expect_equal(intent$region, "")
  expect_false(any(grepl("Ignored", intent$notes)))
  intent <- askGroundContext(list(task = "refine", region = "orbital frontal cortex"), "Add 8 pcw", "en")
  expect_match(intent$notes, "Ignored region 'orbital frontal cortex'", fixed = TRUE)
  expect_length(intent$ignored, 1L)
})

test_that("a negated gene is left out of the one-gene question and the question stays open", {
  localEntry()
  reads <- 0L
  local_mocked_bindings(genMut = function(id, study, expr = NULL, meth = NULL, output = "full", ...) {
    reads <<- reads + 1L
    if (identical(output, "probes")) return(entryProbes(id))
    d <- entryMeth()
    d[, c("gene", "sample", "patient", "sample_type", "status", "expression_CD274", paste0("methylation_", meth))]
  })
  local_mocked_bindings(askIntent = function(question, previous) {
    entryIntent("meth_rna", c("CD274", "PDCD1LG2"), study = "TCGA SKCM")
  })
  ask <- function() genAsk("Is methylation correlated with expression for CD274 and PDCD1LG2 in TCGA SKCM?", previous = NULL)
  # Chinese and English: the named gene is excluded, nothing else is chosen, so the question stays.
  for (reply in c("不要 CD274", "Not CD274", "别选 CD274", "I don't want CD274")) {
    q <- ask()
    reads <- 0L
    expect_message(q2 <- genAsk(reply), "CD274", info = reply)
    expect_s3_class(q2, "gk_question")
    expect_equal(q2$field, "genes_one", info = reply)
    expect_equal(reads, 0L, info = reply)
  }
  # The message follows the session language, set by the first question.
  zh <- genAsk("TCGA SKCM 中 CD274 和 PDCD1LG2 的甲基化与表达相关吗？", previous = NULL)
  expect_message(genAsk("不要 CD274", previous = zh), "已排除 CD274。请写明要用哪一个（PDCD1LG2）")
  expect_message(genAsk("Not CD274", previous = ask()), "Left out CD274")
  # The other gene named explicitly is chosen.
  for (reply in c("不要 CD274，选 PDCD1LG2", "Not CD274 but PDCD1LG2")) {
    q2 <- suppressMessages(genAsk(reply, previous = ask()))
    expect_equal(q2$field, "probe", info = reply)
    expect_equal(q2$state$intent$genes, "PDCD1LG2", info = reply)
    expect_equal(q2$state$intent$study_code, "SKCM")
  }
  # Every option negated: still the question.
  q2 <- suppressMessages(genAsk("两个都不要：不要 CD274，也不要 PDCD1LG2", previous = ask()))
  expect_equal(q2$field, "genes_one")
})

test_that("a sample type added in a probe switch is checked against the cohort first", {
  localEntry()
  reads <- 0L
  local_mocked_bindings(genMut = function(id, study, expr = NULL, meth = NULL, output = "full", ...) {
    if (identical(output, "probes")) return(entryProbes(id))
    reads <<- reads + 1L
    d <- entryMeth()
    d[, c("gene", "sample", "patient", "sample_type", "status", "expression_CD274", paste0("methylation_", meth))]
  })
  sample <- "metastatic"
  local_mocked_bindings(askIntent = function(question, previous) {
    entryIntent("meth_rna", "CD274", study = "SKCM", probe = "cg02823866", sample_type = sample)
  })
  start <- function(text) {
    sample <<- "metastatic"
    r <- suppressMessages(genAsk(text, previous = NULL))
    expect_equal(r$plan$slots$sample_type$value, "Metastatic")
    sample <<- ""
    reads <<- 0L
    r
  }
  # Chinese: recurrent tumours are absent from the cohort, so the user decides before any switch runs.
  start("SKCM 转移灶中 CD274 cg02823866 甲基化与 RNA 的相关")
  expect_message(q <- genAsk("换探针，也纳入复发灶"), "没有复发灶")
  expect_s3_class(q, "gk_question")
  expect_equal(q$field, "sample_type")
  expect_equal(reads, 0L)
  expect_match(q$options$label[1], "按现有样本范围继续")
  expect_match(q$options$label[1], "转移灶")
  expect_false(any(grepl("复发灶", q$options$label)))
  # Continuing keeps the metastatic scope and then makes the probe switch.
  expect_message(r <- genAsk("继续"), "cg15837913")
  expect_equal(r$plan$slots$probe$value, "cg15837913")
  expect_equal(r$plan$slots$sample_type$value, "Metastatic")
  expect_equal(unique(r$tables$s2$sample_type), "Metastatic")
  # Declining stops without reading data.
  start("SKCM 转移灶中 CD274 cg02823866 甲基化与 RNA 的相关")
  q <- suppressMessages(genAsk("换探针，也纳入复发灶"))
  expect_message(done <- genAsk("不继续", previous = q), "停")
  expect_false(inherits(done, "gk_question"))
  expect_equal(reads, 0L)
  # English.
  start("CD274 methylation (cg02823866) versus mRNA in SKCM, metastatic samples only")
  expect_message(q <- genAsk("Switch the probe and also include recurrent tumours"), "no Recurrent Solid Tumor")
  expect_equal(q$field, "sample_type")
  expect_match(q$options$label[1], "Continue with the current samples \\(Metastatic\\)")
  expect_equal(reads, 0L)
  r <- suppressMessages(genAsk("1"))
  expect_equal(r$plan$slots$probe$value, "cg15837913")
  expect_equal(r$plan$slots$sample_type$value, "Metastatic")
  # A present type is still added directly.
  start("CD274 methylation (cg02823866) versus mRNA in SKCM, metastatic samples only")
  r <- suppressMessages(genAsk("Switch the probe and also include primary tumours"))
  expect_setequal(r$main$summary$group, c("Metastatic", "Primary Solid Tumor"))
})
