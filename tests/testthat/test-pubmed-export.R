test_that("PubMed preview, annual trend and Excel share the same search", {
  skip_if_not("package:genekitr" %in% search())
  queries <- character()
  lookup <- function(endpoint, query, xml = FALSE) {
    if (endpoint == "esearch") {
      queries <<- c(queries, query[["term"]])
      ids <- c("123", "456", "789")
      return(list(esearchresult = list(count = "3", idlist = head(ids, as.integer(query[["retmax"]])))))
    }
    ids <- strsplit(query[["id"]], ",", fixed = TRUE)[[1L]]
    if (endpoint == "esummary") {
      records <- list("123" = list(pubdate = "2020 Mar", pmcrefcount = "7"),
                      "456" = list(epubdate = "2022 May", pmcrefcount = ""),
                      "789" = list(pmcrefcount = "11"))
      return(list(result = c(list(uids = ids), records[ids])))
    }
    nodes <- paste0("<PubmedArticle><MedlineCitation><PMID>", ids,
                   "</PMID><Article><ArticleTitle>Example</ArticleTitle>",
                   "<Abstract><AbstractText>Example text.</AbstractText></Abstract>",
                   "</Article></MedlineCitation></PubmedArticle>")
    xml2::read_xml(paste0("<PubmedArticleSet>", paste(nodes, collapse = ""), "</PubmedArticleSet>"))
  }
  testthat::local_mocked_bindings(pubmedNcbiRequest = lookup, .package = "genekitr")
  export <- tempfile(fileext = ".xlsx")
  on.exit(unlink(export))
  expect_no_message(preview <- getPubmed("TP53", "glioblastoma", num = 1,
                                         progress = FALSE)$TP53)
  trend <- getPubmed("TP53", "glioblastoma", num = 1, trend = TRUE)$TP53
  full <- getPubmed("TP53", "glioblastoma", num = 1, trend = TRUE, excel = export)$TP53
  expect_identical(attr(preview, "hit_count"), full$summary$filtered_hits)
  expect_identical(preview$pmid, full$papers$pmid[1L])
  expect_identical(trend$trend, full$trend)
  expect_equal(sum(trend$trend$papers), 3)
  expect_equal(trend$trend$papers[match(2020:2022, trend$trend$year)], c(1, 0, 1))
  expect_equal(trend$trend$papers[is.na(trend$trend$year)], 1)
  expect_s3_class(trend$plot, "ggplot")
  current_year <- format(Sys.Date(), "%Y")
  x_axis <- ggplot2::ggplot_build(trend$plot)$layout$panel_params[[1L]]$x
  expect_true(current_year %in% x_axis$get_labels())
  expect_identical(full$papers$year, c(2020L, 2022L, NA_integer_))
  expect_identical(full$papers$cited_by, c(7L, NA_integer_, 11L))
  expect_equal(nrow(openxlsx::read.xlsx(export, sheet = "Papers")), 3)
  expect_equal(length(unique(queries[grepl("glioblastoma", queries, fixed = TRUE)])), 1)
  progress <- capture.output(invisible(suppressMessages(
    getPubmed("TP53", "glioblastoma", num = 1, trend = TRUE, progress = TRUE)
  )))
  expect_length(progress, 1L)
  expect_match(progress, "\r", fixed = TRUE)
  expect_match(progress, "100%", fixed = TRUE)
  quiet <- capture.output(invisible(getPubmed("TP53", "glioblastoma", num = 1,
                                               trend = TRUE, progress = FALSE)))
  expect_length(quiet, 0L)
  cited <- getPubmed("TP53", "glioblastoma", num = 1, sort = "cited")$TP53
  expect_identical(cited$pmid, "789")
})

test_that("PubMed exports resume article batches and verify complete PMIDs", {
  dir <- withr::local_tempdir()
  excel <- file.path(dir, "papers.xlsx")
  ids <- as.character(1:101)
  failed <- TRUE
  fetches <- character()
  lookup <- function(endpoint, query, xml = FALSE) {
    if (endpoint == "esearch") {
      return(list(esearchresult = list(count = "101", idlist = head(ids, as.integer(query[["retmax"]])))))
    }
    batch <- strsplit(query[["id"]], ",", fixed = TRUE)[[1L]]
    if (endpoint == "esummary") {
      records <- lapply(batch, function(id) list(pubdate = "2022 May"))
      return(list(result = c(list(uids = batch), stats::setNames(records, batch))))
    }
    fetches <<- c(fetches, batch[1L])
    if (batch[1L] == "101" && failed) stop("Temporary timeout")
    articles <- paste0("<PubmedArticle><MedlineCitation><PMID>", batch,
                      "</PMID></MedlineCitation></PubmedArticle>")
    xml2::read_xml(paste0("<PubmedArticleSet>", paste(articles, collapse = ""), "</PubmedArticleSet>"))
  }
  if ("package:genekitr" %in% search()) {
    testthat::local_mocked_bindings(pubmedNcbiRequest = lookup, .package = "genekitr")
  } else {
    rlang::local_bindings(pubmedNcbiRequest = lookup, .env = .GlobalEnv)
  }
  expect_error(getPubmed("TP53", "glioblastoma", excel = excel), "Temporary timeout")
  expect_false(file.exists(excel))
  failed <- FALSE
  result <- getPubmed("TP53", "glioblastoma", excel = excel)$TP53
  expect_identical(fetches, c("1", "101", "101", "101"))
  expect_identical(result$excel, normalizePath(excel, winslash = "/", mustWork = TRUE))
  expect_identical(result$papers$pmid, ids)
  expect_identical(openxlsx::read.xlsx(excel, sheet = "Papers")$pmid, ids)
  expect_identical(list.files(dir, all.files = TRUE, no.. = TRUE), "papers.xlsx")
})

test_that("large searches add disjoint PMID ranges while retaining the leading order", {
  leading <- as.character(5001:14999)
  all_ids <- as.character(1:15000)
  lookup <- function(query, sort, limit) {
    if (endsWith(query, " 1:999999999[UID]")) return(list(count = 15000, ids = leading))
    if (endsWith(query, " 1:500000000[UID]")) {
      return(list(count = 15000, ids = leading))
    }
    if (endsWith(query, " 1:250000000[UID]")) {
      return(list(count = 7500, ids = all_ids[1:7500]))
    }
    if (endsWith(query, " 250000001:500000000[UID]")) {
      return(list(count = 7500, ids = all_ids[7501:15000]))
    }
    list(count = 0, ids = character())
  }
  if ("package:genekitr" %in% search()) {
    testthat::local_mocked_bindings(pubmedNcbiSearch = lookup, .package = "genekitr")
  } else {
    rlang::local_bindings(pubmedNcbiSearch = lookup, .env = .GlobalEnv)
  }
  result <- pubmedNcbiComplete("TP53", "relevance", list(count = 15000, ids = leading),
                               function(...) NULL)
  expect_identical(head(result$ids, 9999L), leading)
  expect_setequal(result$ids, all_ids)
})
