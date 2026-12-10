intent <- function(task, genes = character(), organism = "unknown", study = "", region = "", stage = "",
                   probe = "", sample_type = "", change_probe = FALSE) {
  list(task = task, genes = genes, organism = organism, study = study, region = region, stage = stage,
       probe = probe, sample_type = sample_type, change_probe = change_probe,
       model = list(name = "mock", digest = "000000000000"))
}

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

test_that("ambiguous regions list the catalog matches with coverage", {
  local_mocked_bindings(genExpr = mockDev)
  local_mocked_bindings(askIntent = function(question, previous) intent("dev_expression", "TCF7L2", "human"))
  q <- genAsk("TCF7L2 在人胎儿皮层")
  expect_s3_class(q, "gk_question")
  expect_equal(q$options$label, c("occipital neocortex", "primary visual cortex (striate cortex, area V1/17)",
                                  "All of these, shown separately"))
  expect_match(q$options$detail[2], "12 pcw to 13 pcw, 2 stages, max donors 3")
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
