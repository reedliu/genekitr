# These tests check planning; the single-entry flow is in test-genAsk-entry.R.
withr::local_options(genekitr.ask_run = FALSE, genekitr.ask_session = FALSE, genekitr.ask_lang = "en",
                     .local_envir = teardown_env())

intent <- function(task, genes = character(), organism = "unknown", study = "", region = "", stage = "",
                   probe = "", sample_type = "", other_condition = "", change_probe = FALSE) {
  list(task = task, genes = genes, organism = organism, study = study, region = region, stage = stage,
       probe = probe, sample_type = sample_type, other_condition = other_condition, change_probe = change_probe,
       model = list(name = "mock", digest = "000000000000"))
}

# Planning must not query public sources unless a probe list is needed and allowed.
noNetwork <- function(...) stop("network query during planning")

mockDev <- function(id, atlas, org = "human", output = "full", ...) {
  v1 <- "primary visual cortex (striate cortex, area V1/17)"
  data.frame(gene = "TCF7L2",
             group = c("occipital neocortex", "occipital neocortex", v1, v1, v1, "dorsal thalamus",
                       "hippocampus (hippocampal formation)"),
             stage = c("8 pcw", "9 pcw", "12 pcw", "13 pcw", "2 yrs", "9 pcw", "12 pcw"),
             expression = c(3.7, 10.1, 0.5, 0.9, 4.3, 620, 2), q25 = NA, q75 = NA,
             n = c(1, 1, 3, 3, 1, 1, 2), donors = c(1, 1, 3, 3, 1, 1, 2))
}

mockProbes <- function(id, study = "SKCM", output = "probes", ...) {
  data.frame(gene = id, probe = rep(c("cg15837913", "cg02823866", "cg13474877"), each = 2),
             transcript = "NM_014143", region = rep(c("TSS1500", "TSS200", "5'UTR"), each = 2),
             sample_type = rep(c("Metastatic", "Primary Solid Tumor"), 3), total = rep(c(367, 81), 3),
             methylation_n = rep(c(367, 77), 3), paired_n = c(366, 76, 367, 76, 367, 76))
}

body <- function(p) {
  s <- strsplit(planScript(p), "\n", fixed = TRUE)[[1]]
  s[!startsWith(s, "#")]
}
handPlan <- function(name) readPlan(system.file("extdata", "plans", name, package = "genekitr"))

test_that("genes and context the model adds are dropped unless written in the request", {
  local_mocked_bindings(askIntent = function(question, previous) {
    intent("dev_expression", genes = c("SOX2"), organism = "human", region = "海马")
  })
  q <- genAsk("Where is it expressed in the developing human brain?")
  expect_s3_class(q, "gk_question")
  expect_equal(q$field, "genes")
  expect_match(q$state$notes, "Ignored gene SOX2", all = FALSE)
  expect_match(q$state$notes, "Ignored region", all = FALSE)
})

test_that("a missed stage is read from the request and labels are asked when they change the result", {
  local_mocked_bindings(genExpr = mockDev)
  local_mocked_bindings(askIntent = function(question, previous) {
    if (is.null(previous)) intent("dev_expression", "TCF7L2", "human") else intent("refine")
  })
  p1 <- genAsk("看 TCF7L2 在人胎儿脑的哪些区域表达")
  expect_s3_class(p1, "gk_plan")
  expect_equal(p1$slots$stage_suffix$value, "pcw")
  q <- genAsk("只看视觉皮层", previous = p1)
  expect_s3_class(q, "gk_question")
  expect_equal(nrow(q$options), 2L)
  expect_match(q$options$detail[2], "occipital neocortex: 8 pcw to 9 pcw")
  p2 <- genAsk("2", previous = q)
  expect_equal(p2$parent, p1$id)
  expect_equal(p2$slots$tissue$origin, "answer")
  expect_identical(body(p2), body(handPlan("tcf7l2-visual.json")))
  p_only <- genAsk("1", previous = q)
  expect_equal(p_only$slots$tissue$value, "primary visual cortex (striate cortex, area V1/17)")
  expect_message(same <- genAsk("7", previous = q), "Choose a number")
  expect_s3_class(same, "gk_question")
})

test_that("ambiguous regions list the bundled catalog matches with coverage", {
  local_mocked_bindings(genExpr = noNetwork)
  local_mocked_bindings(askIntent = function(question, previous) intent("dev_expression", "TCF7L2", "human"))
  q <- genAsk("TCF7L2 在人胎儿皮层")
  expect_s3_class(q, "gk_question")
  v1 <- "primary visual cortex (striate cortex, area V1/17)"
  expect_true(all(c("occipital neocortex", v1) %in% q$options$label))
  expect_true(all(grepl("cortex", head(q$options$label, -1))))
  expect_equal(tail(q$options$label, 1), "All of these, shown separately")
  expect_equal(q$options$detail[q$options$label == v1], "12 pcw to 37 pcw, 9 stages, max donors 3")
  expect_length(q$state$prechecks, 0L)
})

test_that("cohort and probe are asked, answered without the model, and refined", {
  local_mocked_bindings(genMut = mockProbes)
  calls <- 0L
  local_mocked_bindings(askIntent = function(question, previous) {
    calls <<- calls + 1L
    if (is.null(previous)) intent("meth_rna", "CD274", study = "黑色素瘤") else
      intent("refine", sample_type = "转移灶", change_probe = TRUE)
  })
  q1 <- genAsk("在黑色素瘤里看 CD274 甲基化和 RNA 是否相关")
  expect_equal(q1$options$value, list("SKCM", "UVM"))
  q2 <- genAsk("皮肤的", previous = q1)
  expect_equal(q2$field, "probe")
  expect_equal(q2$options$label, c("cg02823866", "cg15837913", "cg13474877"))
  p <- genAsk("1", previous = q2)
  expect_equal(calls, 1L)
  expect_identical(body(p), body(handPlan("cd274-skcm-strata.json")))
  q3 <- genAsk("只看转移灶，再换一个探针", previous = p)
  expect_false("cg02823866" %in% q3$options$label)
  expect_match(q3$options$detail[1], "paired Metastatic 366$")
  p4 <- genAsk("cg15837913", previous = q3)
  expect_equal(p4$parent, p$id)
  expect_identical(body(p4), body(editPlan(handPlan("cd274-skcm-probe.json"), probe = "cg15837913")))
})

test_that("cohort codes are repaired and unknown probes are not used", {
  local_mocked_bindings(genMut = mockProbes)
  local_mocked_bindings(askIntent = function(question, previous) {
    intent("meth_rna", "CD274", study = "TCGA-SKCM", probe = "cg99999999")
  })
  q <- genAsk("CD274 在 TCGA-SKCM 里甲基化和 RNA 相关吗，探针 cg99999999")
  expect_equal(q$field, "probe")
  expect_match(q$state$notes, "cg99999999 is not an HM450 probe", all = FALSE)
  p <- genAsk("1", previous = q)
  expect_equal(p$slots$study$value, "SKCM")
  expect_equal(p$slots$study$origin, "repaired")
})

test_that("explore plans match the hand-written plan and infer species from symbols", {
  local_mocked_bindings(askIntent = function(question, previous) intent("explore", c("Mbp", "Pdgfra", "Tcf7l2")))
  p <- genAsk("我有 Mbp、Pdgfra 和 Tcf7l2，接下来可以做什么？")
  expect_equal(p$slots$org$origin, "inferred")
  expect_identical(body(p), body(handPlan("explore-opc-mouse.json")))
  expect_null(jsonlite::fromJSON(writePlan(p, withr::local_tempfile(fileext = ".json")))$question)
})

test_that("out-of-scope requests and a missing model return NULL", {
  local_mocked_bindings(askIntent = function(question, previous) intent("unsupported", "BRCA1"))
  expect_message(x <- genAsk("segment MRI images of BRCA1"), "outside")
  expect_null(x)
  local_mocked_bindings(askIntent = function(question, previous) {
    message("The local model is not ready.")
    NULL
  })
  expect_message(expect_null(genAsk("TCF7L2")), "not ready")
})

test_that("the model output is checked before use", {
  expect_error(askCheckIntent(list(task = "run_shell")), "unknown task")
  x <- askCheckIntent(list(task = "explore", genes = list("Mbp", " ", "Mbp"), organism = "fish"))
  expect_equal(x$genes, "Mbp")
  expect_equal(x$organism, "unknown")
})

# --- written conditions: ages ---------------------------------------------------

test_that("single ages, ranges and periods enter the plan (Chinese and English)", {
  local_mocked_bindings(genExpr = noNetwork, genMut = noNetwork)
  cases <- list(
    list(q = "Show TCF7L2 in the human brain only at 12 pcw", stages = "12 pcw"),
    list(q = "看 TCF7L2 在人脑 16周 的表达", stages = "16 pcw"),
    list(q = "看 TCF7L2 在人脑 12到24周 的表达",
         stages = c("12 pcw", "13 pcw", "16 pcw", "17 pcw", "19 pcw", "21 pcw", "24 pcw")),
    list(q = "TCF7L2 in the human brain from 12 to 24 pcw",
         stages = c("12 pcw", "13 pcw", "16 pcw", "17 pcw", "19 pcw", "21 pcw", "24 pcw")),
    list(q = "TCF7L2 在成人大脑哪里表达", stages = c("21 yrs", "23 yrs", "30 yrs", "36 yrs", "37 yrs", "40 yrs")),
    list(q = "TCF7L2 in adolescent human brain", stages = c("13 yrs", "15 yrs", "18 yrs", "19 yrs")),
    list(q = "TCF7L2 在人脑 30岁以上", stages = c("30 yrs", "36 yrs", "37 yrs", "40 yrs")))
  for (case in cases) {
    local_mocked_bindings(askIntent = function(question, previous) intent("dev_expression", "TCF7L2", "human"))
    p <- genAsk(case$q)
    expect_s3_class(p, "gk_plan")
    expect_equal(p$slots$stages$value, case$stages, info = case$q)
    expect_match(paste(planScript(p), collapse = "\n"), "%in%", info = case$q)
  }
})

test_that("mouse ages filter the Allen timeline", {
  local_mocked_bindings(genExpr = noNetwork)
  local_mocked_bindings(askIntent = function(question, previous) intent("dev_expression", "Tcf7l2", "mouse"))
  p <- genAsk("Show Tcf7l2 in the mouse brain only at P14")
  expect_equal(p$slots$stages$value, "P14")
  expect_equal(p$steps[[3]]$from, "s1f")
  expect_match(paste(planScript(p), collapse = "\n"), "s1f <- s1\\[which\\(s1\\[\\[\"stage\"\\]\\] %in% \"P14\"\\)")
  p2 <- genAsk("成年小鼠 Tcf7l2 的表达")
  expect_equal(p2$slots$stages$value, "P56")
  p3 <- genAsk("Tcf7l2 in embryonic mouse brain")
  expect_equal(p3$slots$stages$value, c("E11.5", "E13.5", "E15.5", "E18.5"))
  p0 <- genAsk("Tcf7l2 in the developing mouse brain")
  expect_identical(body(p0), body(askTemplateDev("Tcf7l2", "mouse", "x", "dev", "user")))
})

test_that("a refine changes the earlier age filter instead of keeping it", {
  local_mocked_bindings(genExpr = noNetwork)
  local_mocked_bindings(askIntent = function(question, previous) {
    if (is.null(previous)) intent("dev_expression", "TCF7L2", "human", stage = "prenatal") else
      intent("refine", stage = "adult")
  })
  p1 <- genAsk("Show TCF7L2 in prenatal human brain")
  expect_equal(p1$slots$stage_suffix$value, "pcw")
  p2 <- genAsk("Change to adult only", previous = p1)
  expect_null(p2$slots$stage_suffix)
  expect_equal(p2$slots$stages$value, c("21 yrs", "23 yrs", "30 yrs", "36 yrs", "37 yrs", "40 yrs"))
  local_mocked_bindings(askIntent = function(question, previous) intent("refine", stage = "只看儿童"))
  p3 <- genAsk("改成只看儿童", previous = p1)
  expect_equal(p3$slots$stages$value, c("1 yrs", "2 yrs", "3 yrs", "4 yrs", "8 yrs", "11 yrs"))
})

test_that("ages that cannot be read or have no samples are asked", {
  local_mocked_bindings(genExpr = noNetwork)
  local_mocked_bindings(askIntent = function(question, previous) intent("dev_expression", "TCF7L2", "human"))
  q <- genAsk("TCF7L2 在人脑 60岁以上 的表达")
  expect_equal(q$field, "stage_filter")
  expect_match(q$text, "No BrainSpan ages match")
  expect_equal(tail(q$options$label, 1), "All ages")
  p <- genAsk("6", previous = q)
  expect_equal(p$slots$stages$value, c("21 yrs", "23 yrs", "30 yrs", "36 yrs", "37 yrs", "40 yrs"))
  expect_equal(p$slots$stages$origin, "answer")
  p_all <- genAsk("All ages", previous = q)
  expect_null(p_all$slots$stages)
  local_mocked_bindings(askIntent = function(question, previous) {
    intent("dev_expression", "TCF7L2", "human", stage = "早期")
  })
  q2 <- genAsk("TCF7L2 在人脑早期的表达")
  expect_match(q2$text, "could not read the age condition")
  local_mocked_bindings(askIntent = function(question, previous) intent("dev_expression", "Tcf7l2", "mouse"))
  q3 <- genAsk("Tcf7l2 in adolescent mouse brain")
  expect_equal(q3$field, "stage_filter")
  expect_true("Adult (P56)" %in% q3$options$label)
})

test_that("excluded ages and regions become exclusions", {
  local_mocked_bindings(genExpr = noNetwork)
  local_mocked_bindings(askIntent = function(question, previous) intent("dev_expression", "TCF7L2", "human"))
  p <- genAsk("TCF7L2 in human brain, excluding fetal samples")
  expect_false(any(endsWith(p$slots$stages$value, "pcw")))
  expect_length(p$slots$stages$value, 18L)
  p2 <- genAsk("TCF7L2 在人胎儿脑，排除海马")
  expect_equal(p2$slots$exclude_tissue$value, "hippocampus (hippocampal formation)")
  expect_match(paste(planScript(p2), collapse = "\n"), "!s1\\[\\[\"group\"\\]\\] %in%")
})

# --- written conditions: regions ------------------------------------------------

test_that("the longest region name wins and absent regions are asked", {
  local_mocked_bindings(genExpr = noNetwork)
  local_mocked_bindings(askIntent = function(question, previous) {
    intent("dev_expression", "TCF7L2", "human", region = "丘脑")
  })
  q <- genAsk("TCF7L2 在胎儿下丘脑的表达")
  expect_equal(q$field, "tissue")
  expect_match(q$text, "No BrainSpan region matches '下丘脑'")
  local_mocked_bindings(askIntent = function(question, previous) intent("dev_expression", "TCF7L2", "human"))
  q2 <- genAsk("TCF7L2 in the fetal human hypothalamus")
  expect_match(q2$text, "No BrainSpan region matches 'hypothalam")
  p <- genAsk("TCF7L2 in the human primary visual cortex at 21 pcw")
  expect_equal(p$slots$tissue$value, "primary visual cortex (striate cortex, area V1/17)")
  expect_equal(p$slots$stages$value, "21 pcw")
  expect_null(p$slots$not_applied)
  q3 <- genAsk("TCF7L2 in the human cerebellum at 8 pcw")
  expect_match(q3$text, "has no BrainSpan samples at the selected ages")
})

test_that("mouse region requests are raised, then continued or stopped", {
  local_mocked_bindings(genExpr = noNetwork)
  local_mocked_bindings(askIntent = function(question, previous) intent("dev_expression", "Tcf7l2", "mouse"))
  for (text in c("小鼠 Tcf7l2 在海马的发育表达", "Tcf7l2 in the developing mouse hippocampus")) {
    q <- genAsk(text)
    expect_equal(q$field, "condition", info = text)
    expect_match(q$text, "mouse atlas plan has no region filter", info = text)
    p <- genAsk("1", previous = q)
    expect_s3_class(p, "gk_plan")
    expect_true(p$slots$not_applied$value %in% c("海马", "hippocamp"))
    expect_message(stopped <- genAsk("2", previous = q), "Stopped")
    expect_null(stopped)
  }
})

# --- written conditions: sample types and other subgroups ------------------------

test_that("excluded sample types are excluded, not selected (Chinese and English)", {
  local_mocked_bindings(genMut = mockProbes)
  local_mocked_bindings(askIntent = function(question, previous) intent("meth_rna", "CD274", study = "SKCM"))
  for (text in c("Compare CD274 methylation and RNA in SKCM, excluding metastatic samples, at cg02823866",
                 "SKCM 中排除转移灶，看 CD274 cg02823866 甲基化和 RNA")) {
    p <- genAsk(text)
    expect_null(p$slots$sample_type, info = text)
    expect_equal(p$slots$exclude_sample_type$value, "Metastatic", info = text)
    script <- paste(planScript(p), collapse = "\n")
    expect_match(script, "!s1\\[\\[\"sample_type\"\\]\\] %in% \"Metastatic\"", info = text)
    expect_match(script, "by = \"sample_type\"", info = text)
  }
  p2 <- genAsk("CD274 cg02823866 methylation and RNA in SKCM metastases")
  expect_equal(p2$slots$sample_type$value, "Metastatic")
})

test_that("sample types absent from the cohort are asked with the available types", {
  local_mocked_bindings(genMut = mockProbes)
  local_mocked_bindings(askIntent = function(question, previous) intent("meth_rna", "CD274", study = "SKCM"))
  for (text in c("SKCM 复发样本里 CD274 cg02823866 甲基化和 RNA 相关吗",
                 "CD274 cg02823866 methylation and RNA in recurrent SKCM tumors")) {
    q <- genAsk(text)
    expect_equal(q$field, "sample_type", info = text)
    expect_match(q$text, "no Recurrent Solid Tumor samples", info = text)
    expect_equal(q$options$label, c("Metastatic", "Primary Solid Tumor", "All sample types, analyzed separately"))
    p <- genAsk("2", previous = q)
    expect_equal(p$slots$sample_type$value, "Primary Solid Tumor")
    expect_equal(p$slots$sample_type$origin, "answer")
  }
  local_mocked_bindings(askIntent = function(question, previous) {
    intent("meth_rna", "CD274", study = "SKCM", probe = "cg02823866", sample_type = "外周血")
  })
  q2 <- genAsk("SKCM 外周血 样本中 CD274 cg02823866 甲基化和 RNA")
  expect_match(q2$text, "could not match")
})

test_that("conditions without a filter are asked, and continuing records them", {
  local_mocked_bindings(genMut = mockProbes)
  local_mocked_bindings(askIntent = function(question, previous) intent("meth_rna", c("CD274", "BRAF")))
  q <- genAsk("在 BRAF 突变的黑色素瘤 SKCM 里看 CD274 cg02823866 甲基化和 RNA 的相关")
  expect_equal(q$field, "condition")
  expect_match(q$text, "'BRAF 突变' cannot be applied")
  expect_match(q$state$notes, "BRAF describes a condition", all = FALSE)
  p <- genAsk("1", previous = q)
  expect_equal(p$slots$genes$value, "CD274")
  expect_equal(p$slots$not_applied$value, "BRAF 突变")
  expect_match(p$notes, "Not applied", all = FALSE)
  expect_message(expect_null(genAsk("Stop here", previous = q)), "Stopped")
  local_mocked_bindings(askIntent = function(question, previous) intent("meth_rna", "CD274", study = "SKCM"))
  q2 <- genAsk("CD274 cg02823866 methylation vs RNA in SKCM, women only")
  expect_match(q2$text, "'women only' cannot be applied")
  q3 <- genAsk("SKCM 脑转移灶中 CD274 cg02823866 甲基化与 RNA")
  expect_match(q3$text, "'脑转移' cannot be applied")
  p3 <- genAsk("1", previous = q3)
  expect_equal(p3$slots$sample_type$value, "Metastatic")
  expect_equal(p3$slots$not_applied$value, "脑转移")
  q4 <- genAsk("CD274 cg02823866 methylation and RNA in SKCM patients with BRAF-mutant brain metastases")
  expect_equal(q4$field, "condition")
})

test_that("conditions outside the task are asked or recorded", {
  local_mocked_bindings(genExpr = noNetwork, genMut = mockProbes)
  local_mocked_bindings(askIntent = function(question, previous) intent("dev_expression", "TCF7L2", "human"))
  q <- genAsk("TCF7L2 in fetal human brain, male donors only")
  expect_equal(q$field, "condition")
  expect_match(q$text, "filter by region and age only")
  local_mocked_bindings(askIntent = function(question, previous) intent("meth_rna", "CD274", study = "SKCM"))
  q2 <- genAsk("SKCM 中 CD274 cg02823866 甲基化和 RNA，只看 40岁以上")
  expect_match(q2$text, "'40岁以上' cannot be applied")
  local_mocked_bindings(askIntent = function(question, previous) intent("explore", c("Mbp", "Pdgfra")))
  p <- genAsk("Mbp 和 Pdgfra 在成年小鼠皮层里，下一步做什么")
  # A gene list with an age asks for expression there; the mouse region is asked about once.
  expect_equal(p$field, "condition")
  expect_match(p$text, "mouse atlas plan has no region filter")
  p2 <- askAnswer("1", p)
  expect_equal(p2$task, "dev_timeline")
  expect_equal(p2$slots$stages$value, "P56")
  expect_equal(p2$slots$not_applied$value, "皮层")
})

test_that("results warn about conditions that were not applied", {
  result <- list(plan = list(task = "dev_expression", main = "s1", steps = list(list(id = "s1")),
                             slots = list(not_applied = list(value = "BRAF 突变"))),
                 main = data.frame(gene = character(), donors = numeric()), counts = list())
  out <- askInterpret(result)
  expect_match(out$cautions, "Requested but not applied: 'BRAF", all = FALSE)
})

# --- local planning ---------------------------------------------------------------

test_that("local planning sends no query and asks before listing probes", {
  local_mocked_bindings(genExpr = noNetwork, genMut = noNetwork)
  local_mocked_bindings(askIntent = function(question, previous) intent("dev_expression", "TCF7L2", "human"))
  p <- genAsk("TCF7L2 in the human primary visual cortex at 21 pcw", local = TRUE)
  expect_equal(p$planning, "local")
  expect_length(p$prechecks, 0L)
  local_mocked_bindings(askIntent = function(question, previous) intent("meth_rna", "CD274", study = "SKCM"))
  p2 <- genAsk("CD274 cg02823866 methylation and RNA in SKCM metastases", local = TRUE)
  expect_equal(p2$slots$probe$value, "cg02823866")
  expect_equal(p2$slots$sample_type$value, "Metastatic")
  expect_match(p2$notes, "not prechecked", all = FALSE)
  expect_length(p2$prechecks, 0L)
  withr::local_options(genekitr.ask_local = TRUE)
  q <- genAsk("在 SKCM 转移灶里看 CD274 甲基化和 RNA")
  expect_equal(q$field, "probe_local")
  expect_match(q$options$label, "sends CD274 and SKCM to cBioPortal")
  p3 <- genAsk("cg02823866", previous = q)
  expect_equal(p3$slots$probe$value, "cg02823866")
  expect_equal(p3$planning, "local")
  local_mocked_bindings(genMut = mockProbes)
  q2 <- genAsk("1", previous = q)
  expect_equal(q2$field, "probe")
  expect_length(q2$state$prechecks, 1L)
  p4 <- genAsk("1", previous = q2)
  expect_equal(p4$planning, "network prechecks allowed")
  expect_error(genAsk("x", local = NA), "'local' must be TRUE or FALSE")
})

test_that("a network precheck names its destination and fields first", {
  local_mocked_bindings(genMut = mockProbes)
  local_mocked_bindings(askIntent = function(question, previous) intent("meth_rna", "CD274", study = "SKCM"))
  expect_message(genAsk("CD274 methylation and RNA in SKCM"), "sending CD274 and SKCM to cBioPortal")
})

test_that("a cohort code inside longer cohort text is used", {
  local_mocked_bindings(genMut = noNetwork)
  for (study in c("SKCM metastases", "黑色素瘤 SKCM")) {
    local_mocked_bindings(askIntent = function(question, previous) intent("meth_rna", "CD274", study = study))
    p <- genAsk(paste("CD274 cg02823866 methylation and RNA in", study), local = TRUE)
    expect_equal(p$slots$study$value, "SKCM", info = study)
  }
})

test_that("whole-brain words are not regions, and genes the model missed are read from the request", {
  local_mocked_bindings(genExpr = noNetwork, genMut = mockProbes)
  for (region in c("脑", "成人大脑", "human brain")) {
    local_mocked_bindings(askIntent = function(question, previous) {
      intent("dev_expression", "TCF7L2", "human", region = region)
    })
    p <- genAsk(paste("TCF7L2", region, "16 pcw"))
    expect_s3_class(p, "gk_plan")
    expect_null(p$slots$tissue)
    expect_equal(p$slots$stages$value, "16 pcw")
  }
  local_mocked_bindings(askIntent = function(question, previous) {
    intent("meth_rna", character(), study = "SKCM", sample_type = "排除转移灶")
  })
  p2 <- genAsk("SKCM 中排除转移灶，看 CD274 cg02823866 甲基化和 RNA")
  expect_equal(p2$slots$genes$value, "CD274")
  expect_equal(p2$slots$exclude_sample_type$value, "Metastatic")
  expect_match(p2$notes, "Read gene CD274 from the request", all = FALSE)
  expect_equal(askGeneTokens("Compare CD274 methylation and RNA in SKCM at cg02823866 and 12 pcw"), "CD274")
})
