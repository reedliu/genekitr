test_that("short target names preserve existing arguments", {
  local_mocked_bindings(convertGeneIds = function(id, transTo, ...) transTo)
  expect_identical(transId("TP53"), "entrezid")
  expect_identical(transId("6248", to = "symbol"), transId("6248", "symbol"))
  expect_identical(transId("TP53", to = c("symbol", "ensembl")),
                   transId("TP53", transTo = c("symbol", "ensembl")))
  expect_error(transId("6248", "symbol", to = "ensembl"), "either")
})

test_that("history is opt-in, versioned, and never expands a query", {
  x <- structure(data.frame(input_id = c("6248","DDI2","TP53","DDI2",NA),
                            entrezid = c("84301","84301","7157","84301",NA)),
                 mapping_audit = list(example = TRUE),
                 annotation_version = list(date = "2026-12-02"))
  local_mocked_bindings(queryGenInfo = function(...) x, sharedAnnotationURL = function(...) "mock")
  expect_identical(genInfo("DDI2"), x)
  y <- genInfo("DDI2", history = TRUE)
  expect_identical(y$input_id, x$input_id)
  expect_identical(y$history[c(1,2,4)], rep("6248 -> 84301 (2026-10-22)",3))
  expect_true(is.na(y$history[5]))
  expect_match(y$history[3], "146749 -> 7157")
  expect_match(y$history[3], "553989 -> 7157")
  expect_identical(attr(y,"mapping_audit"), attr(x,"mapping_audit"))
  attr(x, "annotation_version")$date <- "2026-10-21"
  expect_identical(addGeneHistory(x, "hsapiens")$history[1], "No replacement recorded")
  expect_identical(addGeneHistory(x, "mmusculus")$history[1], "No replacement recorded")
  expect_identical(nrow(addGeneHistory(x[FALSE,], "hsapiens")),0L)
})

test_that("unsupported requests are caught before fetching annotation", {
  expect_error(genInfo("DDI2", history = NA), "TRUE or FALSE")
  expect_error(genInfo("rs429358", history = TRUE), "rsIDs")
  expect_error(genInfo("DDI2", history = TRUE, hgVersion = "v19"), "v38")
  expect_error(genInfo("DDI2", history = TRUE, org = "rat"), "human or mouse")
})
