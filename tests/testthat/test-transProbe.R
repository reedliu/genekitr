test_that("probe platforms can be listed and reused across species", {
  testthat::local_mocked_bindings(probAnno = function(org) {
    expect_identical(org, "mmusculus")
    data.frame(ensembl = c("ENSMUSG1", "ENSMUSG2"),
               affy_mouse_430a = c("1_at", "2_at"),
               affy_mouse_430b = c("3_at", "4_at"))
  })
  catalog <- transProbe(org = "mouse")
  expect_identical(catalog$platform, c("affy_mouse_430a", "affy_mouse_430b"))
  mapped <- transProbe("1_at", "ensembl", "mouse", platform = toupper(catalog$platform[1L]))
  expect_identical(mapped$ensembl, "ENSMUSG1")
  expect_error(transProbe("1_at", "ensembl", "mouse", platform = "mouse_430"),
               "matches multiple names")
  expect_error(transProbe("1_at", "ensembl", "mouse", platform = "ensembl"),
               "transProbe(org", fixed = TRUE)
})

test_that("human platform choices are available before downloading probes", {
  testthat::local_mocked_bindings(probAnno = function(org) stop("Unexpected reference lookup"))
  platforms <- transProbe(org = "human")
  expect_true("affy_hg_u133_plus_2" %in% platforms$platform)
  expect_false(anyDuplicated(platforms$platform) > 0L)
})
