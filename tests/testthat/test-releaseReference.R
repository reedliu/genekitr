test_that("a release reference is verified before caching and reused offline", {
  cache <- withr::local_tempdir()
  withr::local_envvar(R_USER_CACHE_DIR = cache)
  expected <- "e102e6bee7171ac60864e4f2088e1027a195004a47351968fb38701d979366f7"
  local_mocked_bindings(digest = function(object, ...) {
    if (identical(readLines(object), "verified")) expected else "corrupt"
  }, .package = "digest")
  requests <- character()
  online <- TRUE
  local_mocked_bindings(curl_fetch_disk = function(url, path, handle) {
    if (!online) stop("network offline")
    requests <<- c(requests, url)
    writeLines(if (startsWith(url, "https://api.github.com")) "verified" else "corrupt", path)
    list(status_code = 200L)
  }, .package = "curl")

  suppressMessages(path <- releaseReference("paired-geo.rds"))
  expect_length(requests, 2L)
  expect_identical(readLines(path), "verified")
  expect_length(list.files(dirname(path)), 1L)
  online <- FALSE
  expect_identical(releaseReference("paired-geo.rds"), path)
  writeLines("corrupt", path)
  expect_error(suppressMessages(releaseReference("paired-geo.rds")), "download and verify")
  online <- TRUE
  expect_identical(suppressMessages(releaseReference("paired-geo.rds")), path)
  expect_identical(readLines(path), "verified")
})

test_that("fixed references can use the CDN when GitHub is unreachable", {
  withr::local_envvar(R_USER_CACHE_DIR = withr::local_tempdir())
  expected <- "e102e6bee7171ac60864e4f2088e1027a195004a47351968fb38701d979366f7"
  local_mocked_bindings(digest = function(object, ...) {
    if (identical(readLines(object), "verified")) expected else "corrupt"
  }, .package = "digest")
  routes <- character()
  local_mocked_bindings(curl_fetch_disk = function(url, path, handle) {
    routes <<- c(routes, url)
    if (!startsWith(url, "https://cdn.jsdelivr.net/")) stop("route unavailable")
    writeLines("verified", path)
    list(status_code = 200L)
  }, .package = "curl")
  expect_identical(readLines(suppressMessages(releaseReference("paired-geo.rds"))), "verified")
  expect_true(any(startsWith(routes, "https://cdn.jsdelivr.net/")))
})
