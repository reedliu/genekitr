test_that("genGwas ranks all pages without rounding very small P values to zero", {
  requested <- character()
  local_mocked_bindings(curl_fetch_memory = function(url, handle) {
    requested <<- c(requested, url)
    page <- as.integer(sub(".*page=", "", url))
    hit <- grepl("/rs174546/", url, fixed = TRUE)
    body <- list(page = list(number = page, totalPages = if (hit) 2L else 0L,
                             totalElements = if (hit) 2L else 0L))
    if (hit) {
      body$`_embedded` <- list(associations = list(list(
        pValue = if (page == 0L) 1L else 7L, pValueExponent = if (page == 0L) -20L else -1217L,
        traitName = list("Lipid measurement"), accessionId = "GCST90301960", pubmedId = "38448586",
        riskAllele = list(list(label = "rs174546-T")), beta = "0.31 unit decrease")))
    }
    list(status_code = 200L, content = charToRaw(jsonlite::toJSON(body, auto_unbox = TRUE)))
  }, .package = "curl")
  x <- genGwas(c(" RS174546 ", "rs9999999999999", "rs174546"), n = 1, output = "full")
  expect_identical(x$p, c("7e-1217", NA_character_))
  expect_identical(x$allele, c("T", NA_character_))
  expect_identical(x$status, c("reported", "no_catalog_record"))
  expect_identical(x$study_url[1L], "https://www.ebi.ac.uk/gwas/studies/GCST90301960")
  expect_length(requested, 3L)
})
