test_that("annual trends use every matching year and preserve missing years", {
  skip_if_not("package:genekitr" %in% search())
  lookup <- function(url, query, ...) {
    if (!grepl("glioblastoma", query[["query"]], fixed = TRUE)) return(list(hitCount = 9))
    if (query[["resultType"]] == "core") {
      return(list(hitCount = 4, resultList = list(result = data.frame(pmid = "1"))))
    }
    expect_identical(query[["pageSize"]], "1000")
    if (query[["cursorMark"]] == "*") {
      return(list(hitCount = 4, nextCursorMark = "after-first",
                  resultList = list(result = data.frame(pmid = c("1", "2"),
                                                        pubYear = c("2020", "2020")))))
    }
    list(hitCount = 4, resultList = list(result = data.frame(pmid = c("3", "4"),
                                                             pubYear = c("2022", NA))))
  }
  if ("package:genekitr" %in% search()) {
    initial <- function(requests, progress) {
      lapply(requests, function(parameters) {
        tryCatch(do.call(pubmedSearchPage, parameters), error = identity)
      })
    }
    testthat::local_mocked_bindings(contextJson = lookup, pubmedInitialPages = initial,
                                    .package = "genekitr")
  } else {
    rlang::local_bindings(contextJson = lookup, .env = .GlobalEnv)
  }
  expect_message(evidence <- getPubmed("TP53", "glioblastoma", num = 1,
                                        trend = TRUE, progress = TRUE)$TP53,
                 "Fetching article preview, annual counts and search totals")
  expect_no_message(getPubmed("TP53", "glioblastoma", num = 1, trend = TRUE,
                              progress = FALSE))
  expect_equal(evidence$trend$papers[1:3], c(2, 0, 1))
  expect_equal(sum(evidence$trend$papers), 4L)
  expect_equal(evidence$trend$papers[is.na(evidence$trend$year)], 1L)
  expect_equal(nrow(evidence$papers), 1L)
  expect_s3_class(evidence$plot, "ggplot")
})

test_that("full Excel export resumes completed pages and verifies all rows", {
  dir <- withr::local_tempdir()
  excel <- file.path(dir, "papers.xlsx")
  failed <- TRUE
  cursors <- character()
  lookup <- function(url, query, ...) {
    if (query[["resultType"]] == "lite") return(list(hitCount = 4))
    cursor <- query[["cursorMark"]]
    cursors <<- c(cursors, cursor)
    if (cursor != "*" && failed) stop("Temporary timeout")
    id <- if (cursor == "*") "1" else "2"
    response <- list(hitCount = 2, version = "fixture",
                     resultList = list(result = data.frame(pmid = id, title = paste("Paper", id))))
    if (cursor == "*") response$nextCursorMark <- "after-first"
    response
  }
  if ("package:genekitr" %in% search()) {
    testthat::local_mocked_bindings(contextJson = lookup, .package = "genekitr")
  } else {
    rlang::local_bindings(contextJson = lookup, .env = .GlobalEnv)
  }
  expect_error(getPubmed("TP53", "glioblastoma", excel = excel, num = 1), "Temporary timeout")
  expect_false(file.exists(excel))
  failed <- FALSE
  result <- getPubmed("TP53", "glioblastoma", excel = excel, num = 1)$TP53
  expect_identical(cursors, c("*", "after-first", "after-first", "after-first"))
  expect_identical(result$excel, normalizePath(excel))
  expect_identical(result$papers$pmid, c("1", "2"))
  published <- openxlsx::read.xlsx(excel, sheet = "Papers")
  expect_identical(published$pmid, c("1", "2"))
  expect_identical(published$context, rep("glioblastoma", 2))
  expect_identical(list.files(dir, all.files = TRUE, no.. = TRUE), "papers.xlsx")
})

test_that("named fields keep their own queries and retain a failed trend status", {
  skip_if_not("package:genekitr" %in% search())
  lookup <- function(url, query, ...) {
    q <- query[["query"]]
    if (query[["pageSize"]] == "1000" && grepl("organoid", q, fixed = TRUE)) {
      return(list(hitCount = 2, resultList = list(result = data.frame(pmid = "2",
                                                                    pubYear = "2025"))))
    }
    organoid <- grepl("organoid", q, fixed = TRUE)
    id <- if (organoid) "2" else "1"
    list(hitCount = if (organoid) 2 else 1, resultList = list(result = data.frame(pmid = id, pubYear = "2024")))
  }
  if ("package:genekitr" %in% search()) {
    initial <- function(requests, progress) {
      lapply(requests, function(parameters) {
        tryCatch(do.call(pubmedSearchPage, parameters), error = identity)
      })
    }
    testthat::local_mocked_bindings(contextJson = lookup, pubmedInitialPages = initial,
                                    .package = "genekitr")
  } else {
    rlang::local_bindings(contextJson = lookup, .env = .GlobalEnv)
  }

  x <- getPubmed("TP53", list(Glioblastoma = "glioblastoma", Organoid = "organoid"),
                 trend = TRUE)$TP53
  expect_identical(names(x$contexts), c("Glioblastoma", "Organoid"))
  expect_identical(x$contexts$Organoid$papers$pmid, "2")
  expect_null(x$contexts$Organoid[["trend"]])
  expect_match(x$contexts$Organoid$trend_error, "1 of 2")
  expect_identical(unique(x$trend$context), "Glioblastoma")
  expect_s3_class(x$plot, "ggplot")
})
