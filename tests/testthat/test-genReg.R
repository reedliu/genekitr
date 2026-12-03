test_that("genReg compares loss-of-function directions within the requested cells", {
  candidates <- data.frame(gene = c("A", "A", "A", "A", "B"),
                           regulator = c("ACT", "REP", "MIX", "NONE", "ACT"),
                           collectri = c("activation", "repression", "mixed",
                                          "activation", "activation"))
  experiments <- data.frame(gene = "A",
    regulator = c("ACT", "ACT", "ACT", "REP", "MIX", "ACT", "UNLISTED"),
    cell = c(rep("HCT 116", 5), "HeLa", "HCT 116"),
    method = c("siRNA", "knockout", "mutation", rep("shRNA", 4)),
    perturbation = c("Knock_down", "Knock_out", "mutation", rep("Knock_down", 4)),
    log2fc = c(-2, 3, -1, 2, -1, -7, -2), padj = 0.01,
    dataset = paste0("D", 1:7))
  local_mocked_bindings(regCollectri = function(genes) candidates,
                        regGpsa = function(gene, padj) {
                          if (gene == "B") stop("HTTP 429.")
                          experiments
                        })
  expect_message(simple <- genReg(c(" a ", "B"), cell = "hct116"), "GPSAdb query failed for B")
  expect_equal(subset(simple, gene == "A" & regulator == "ACT")[4:6],
               data.frame(supporting = 1L, opposing = 1L, other = 1L),
               ignore_attr = TRUE)
  expect_identical(subset(simple, regulator == "REP")$supporting, 1L)
  expect_identical(subset(simple, regulator == "MIX")$other, 1L)
  expect_identical(subset(simple, regulator == "NONE")$supporting, 0L)
  expect_identical(subset(simple, gene == "B")$supporting, NA_integer_)
  full <- genReg("A", cell = "hct116", output = "full")
  expect_equal(nrow(full), 5L)
  expect_true(all(full$cell == "HCT 116"))
  expect_identical(full$evidence[match(c("D1", "D2", "D3"), full$dataset)],
                   c("supporting", "opposing", "other"))
})

test_that("GPSAdb results distinguish an empty response from a partial response", {
  local_mocked_bindings(contextJson = function(...) {
    list(symbol = "A", padjLt = 0.05, total = 0, items = list())
  })
  expect_identical(nrow(regGpsa("A", 0.05)), 0L)
  testthat::local_mocked_bindings(contextJson = function(...) {
    list(symbol = "A", padjLt = 0.05, total = 5, items = list())
  })
  expect_error(regGpsa("A", 0.05), "incomplete")
  expect_error(genReg("ENSG00000141510"), "human gene symbols")
})
