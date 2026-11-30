test_that("unique conversion prefers a supported human symbol without displacing an old alias", {
  skip_if_not("package:genekitr" %in% search())
  skip_if_not(exists("local_mocked_bindings", asNamespace("testthat"), inherits = FALSE))
  anno <- data.frame(
    symbol = c("GENEA", "OTHER", "OLD_B", "GENEB"),
    entrezid = c("101", "102", "103", "104"),
    ensembl = c("ENSG000001", "ENSG000002", NA, "ENSG000004"),
    hgnc_id = c("HGNC:101", "HGNC:102", NA, "HGNC:104"),
    chr = c(NA, "1", NA, "1"),
    summary = c(NA, "More information", NA, "Current gene")
  )
  index <- data.frame(symbol = c("GENEA", "GENEA", "OLD_B", "OLD_B"), rnum = 1:4)
  testthat::local_mocked_bindings(
    mapEnsOrg = function(...) "hsapiens",
    ensAnno = function(...) anno,
    gentype = function(...) "SYMBOL",
    getOrder = function(...) index,
    .package = "genekitr"
  )
  unique_result <- suppressMessages(transId(c("GENEA", "OLD_B"), "entrez", unique = TRUE))
  expect_identical(unique_result$entrezid, c("101", "104"))
  candidates <- suppressMessages(transId("GENEA", "entrez", unique = FALSE))
  expect_setequal(candidates$entrezid, c("101", "102"))
})
