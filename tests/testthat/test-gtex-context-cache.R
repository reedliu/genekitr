test_that("GTEx v8 cache preserves results and provenance, expires and can be bypassed", {
  withr::local_envvar(R_USER_CACHE_DIR = withr::local_tempdir())
  withr::local_options(genekitr.gtex_cache = TRUE)
  calls <- 0L
  local_mocked_bindings(contextJson = function(url, query, ...) {
    calls <<- calls + 1L
    if (endsWith(url, "/reference/gene")) {
      expect_identical(unname(query["geneId"]), "ENSG00000141510")
      return(list(data = data.frame(geneSymbol = "TP53", gencodeId = "ENSG00000141510.16")))
    }
    list(data = data.frame(tissueSiteDetailId = "Liver", median = 12,
                           ontologyId = "UBERON:0002107"))
  })
  query <- function(id = "ENSG00000141510") contextAtlas(id, "gtex", NULL)
  initial <- query()
  expect_identical(initial$status, "available")
  expect_identical(query("ENSG00000141510.18"), initial)
  expect_equal(calls, 2L)
  cache <- contextGtexCachePath("ENSG00000141510")
  expect_true(Sys.setFileTime(cache, Sys.time() - 25 * 3600))
  query()
  expect_equal(calls, 4L)
  writeLines("invalid snapshot", cache)
  expect_identical(query()$data, initial$data)
  expect_equal(calls, 6L)
  withr::local_options(genekitr.gtex_cache = FALSE)
  expect_identical(query()$data, initial$data)
  expect_equal(calls, 8L)
})

test_that("incomplete responses and outages are retried, and cache failures leave results usable", {
  root <- withr::local_tempdir()
  withr::local_envvar(R_USER_CACHE_DIR = root)
  state <- "unavailable"
  local_mocked_bindings(contextJson = function(url, query, ...) {
    if (state == "unavailable") stop("test outage")
    if (endsWith(url, "/reference/gene")) {
      return(list(data = data.frame(geneSymbol = "OLIG2", gencodeId = "ENSG00000205927.10")))
    }
    list(paging_info = list(numberOfPages = if (state == "paged") 2L else 1L),
         data = data.frame(tissueSiteDetailId = "Liver", median = 3,
                           ontologyId = "UBERON:0002107"))
  })
  query <- function() contextAtlas("OLIG2", "gtex", NULL)
  path <- contextGtexCachePath("OLIG2")
  expect_identical(query()$status, "unavailable")
  expect_false(file.exists(path))
  state <- "paged"
  expect_match(query()$message, "paged")
  expect_false(file.exists(path))
  state <- "available"
  inaccessible <- file.path(root, "regular-file")
  writeLines("cannot create subdirectories here", inaccessible)
  withr::local_envvar(R_USER_CACHE_DIR = inaccessible)
  expect_identical(query()$status, "available")
})
