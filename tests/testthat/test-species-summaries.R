test_that("versioned model-organism summaries retain their row-level source", {
  snapshot <- list(
    data = data.frame(symbol = c("wg", "absent"), entrezid = c("34009", "10"),
                      summary = c("Wingless functional evidence.", NA),
                      summary_source = c("Alliance of Genome Resources", NA)),
    index = data.frame(token = c("wg", "absent"), key = c("wg", "absent"),
                       record = 1:2, type = "symbol"),
    version = list(date = "2026-12-01", version = "fixture")
  )
  testthat::local_mocked_bindings(speciesAnnotation = function(...) snapshot)
  ids <- c("wg", "absent", "unmapped")
  info <- genInfo(ids, org = "fly", fields = "all")
  converted <- transId(ids, org = "fly", keepNA = TRUE, addinfo = TRUE)
  expect_identical(converted$summary, info$summary)
  expect_identical(converted$summary_source, c("Alliance of Genome Resources", NA, NA))
  expect_false("summary" %in% names(transId("wg", org = "fly")))
  collection <- data.frame(term = "T", gene = c("wg", "absent"))
  terms <- transId("T", org = "fly", geneset = collection, addinfo = TRUE)
  expect_equal(terms$summary_source, c("Alliance of Genome Resources", NA))
})
