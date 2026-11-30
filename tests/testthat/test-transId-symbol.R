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

test_that("OrgDb supplements only missing targets and exposes unresolved ties", {
  skip_if_not("package:genekitr" %in% search())
  skip_if_not(exists("local_mocked_bindings", asNamespace("testthat"), inherits = FALSE))
  calls <- list()
  testthat::local_mocked_bindings(
    mapEnsOrg = function(...) "hsapiens",
    ensAnno = function(...) data.frame(),
    gentype = function(id, ...) {
      if (!any(id %in% c("CURRENT", "GENE-beta", "ENSG000001"))) {
        stop("Wrong organism or input id has no match!")
      }
      if (all(grepl("^ENSG", id))) "ENSEMBL" else "SYMBOL"
    },
    genInfo = function(id, ...) {
      response_id <- sub("GENE-beta", "GENE-\u03b2", id, fixed = TRUE)
      targets <- c(CURRENT = "11", "GENE-beta" = "13", ENSG000001 = "12")
      data.frame(input_id = response_id, entrezid = unname(targets[id]))
    },
    orgDbEntrez = function(ids, org) {
      calls[[length(calls) + 1L]] <<- ids
      pairs <- data.frame(input_id = c("OLD", "TIE", "TIE"),
                          entrezid = c("20", "21", "22"), keytype = "ALIAS")
      list(candidates = pairs[pairs$input_id %in% ids, ],
           provenance = list(package = "org.Hs.eg.db", version = "test"))
    },
    .package = "genekitr"
  )
  ids <- c("CURRENT", "OLD", "TIE", "UNKNOWN", NA_character_, "ensg000001.2", "GENE-beta", "OLD")
  result <- suppressMessages(transId(ids, "entrez", unique = TRUE,
                                     keepNA = TRUE, fallback = "orgdb"))
  expect_identical(result$input_id, unique(ids))
  expect_identical(result$entrezid, c("11", "20", NA, NA, NA, "12", "13"))
  expect_identical(calls[[1]], c("OLD", "TIE", "UNKNOWN"))
  audit <- attr(result, "mapping_audit")
  expect_identical(audit$status$status,
                   c("genekitr", "orgdb", "ambiguous_orgdb", "unmatched",
                     "missing_input", "genekitr", "genekitr"))
  expect_false(any(audit$candidates$selected[audit$candidates$input_id == "TIE"]))
  expect_identical(audit$orgdb$version, "test")
  all <- suppressMessages(transId("TIE", "entrez", fallback = "orgdb"))
  expect_setequal(all$entrezid, c("21", "22"))
  expect_error(transId("OLD", "entrez"), "input id has no match")
  expect_error(transId("OLD", "ensembl", fallback = "orgdb"), "to Entrez only")
  expect_equal(nrow(transId(character(), "entrez", fallback = "orgdb")), 0L)
})
