test_that("context cards retain healthy tissue and distinguish an unavailable atlas", {
  lookup <- function(url, query, ...) {
    if (endsWith(url, "/reference/gene")) {
      expect_identical(unname(query["gencodeVersion"]), "v26")
      return(list(data = data.frame(geneSymbol = "TP53", gencodeId = "ENSG00000141510.16")))
    }
    if (endsWith(url, "/medianGeneExpression")) {
      expect_identical(unname(query["gencodeId"]), "ENSG00000141510.16")
      return(list(data = data.frame(tissueSiteDetailId = "Liver", median = 12,
                                    ontologyId = "UBERON:0002107")))
    }
    stop("HTTP 503")
  }
  if ("package:genekitr" %in% search()) {
    testthat::local_mocked_bindings(contextJson = lookup, .package = "genekitr")
  } else {
    rlang::local_bindings(contextJson = lookup, .env = .GlobalEnv)
  }

  context <- geneContext("ENSG00000141510.18", atlas = c("gtex", "tcga"))
  expect_identical(context$atlas$gtex$status, "available")
  expect_identical(context$atlas$gtex$data$median_tpm, 12)
  expect_identical(context$atlas$tcga$status, "unavailable")
  expect_match(context$atlas$tcga$message, "503")
})

test_that("evidence records full search totals, filters and the retrieved papers", {
  lookup <- function(url, query, ...) {
    q <- unname(query["query"])
    expect_match(q, "SRC:MED", fixed = TRUE)
    expect_match(q, 'TITLE_ABS:"TP53" OR TITLE_ABS:"p53"', fixed = TRUE)
    if (!grepl("glioblastoma", q, fixed = TRUE)) return(list(hitCount = 1200))
    if (!grepl("PUB_TYPE", q, fixed = TRUE)) return(list(hitCount = 39))
    expect_match(q, 'PUB_TYPE:"review"', fixed = TRUE)
    expect_match(q, 'ISSN:"0028-0836"', fixed = TRUE)
    expect_identical(unname(query["sort"]), "CITED desc")
    records <- data.frame(pmid = "123", title = "Example", citedByCount = 20L)
    records$journalInfo <- data.frame(journal = I(data.frame(title = "Example journal")))
    records$pubTypeList <- data.frame(pubType = I(list(c("Review", "Journal Article"))))
    list(hitCount = 3, version = "fixture", resultList = list(result = records))
  }
  if ("package:genekitr" %in% search()) {
    testthat::local_mocked_bindings(contextJson = lookup, .package = "genekitr")
  } else {
    rlang::local_bindings(contextJson = lookup, .env = .GlobalEnv)
  }

  x <- getPubmed("TP53", "glioblastoma", num = 1, evidence = TRUE, aliases = "p53",
                 publication_type = "review", journal_issn = "0028-0836", sort = "cited")$TP53
  expect_equal(unlist(x$summary[1, -1], use.names = FALSE), c(1200, 39, 3, 1))
  expect_identical(x$papers$journal, "Example journal")
  expect_identical(x$papers$publication_type, "Review; Journal Article")
  expect_identical(x$papers$url, "https://pubmed.ncbi.nlm.nih.gov/123/")
})

test_that("literature results survive a failed supplementary count", {
  lookup <- function(url, query, ...) {
    if (query[["resultType"]] == "core") return(list(hitCount = 0))
    stop("Timeout")
  }
  if ("package:genekitr" %in% search()) {
    testthat::local_mocked_bindings(contextJson = lookup, .package = "genekitr")
  } else {
    rlang::local_bindings(contextJson = lookup, .env = .GlobalEnv)
  }
  x <- getPubmed("FOXP3", "a model", evidence = TRUE)$FOXP3
  expect_equal(x$summary$context_hits, 0)
  expect_true(is.na(x$summary$gene_hits))
  expect_match(x$count_errors$gene, "Timeout")
  expect_equal(nrow(x$papers), 0)
})
