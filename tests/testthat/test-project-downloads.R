test_that("only the two known OSS endpoints are interchangeable", {
  direct <- "https://genekitr-china.oss-cn-shenzhen.aliyuncs.com/file"
  accelerated <- paste0(web.url, "/file")
  expect_identical(projectOssRoutes(accelerated), c(accelerated, direct))
  expect_identical(projectOssRoutes(direct), c(direct, accelerated))
  custom <- "https://mirror.example.org/file"
  expect_identical(projectOssRoutes(custom), custom)
})

test_that("a damaged annotation release can fall back as a complete verified bundle", {
  root <- withr::local_tempdir()
  withr::local_envvar(R_USER_CACHE_DIR = file.path(root, "cache"))
  ref <- file.path(root, "entrez-reference.tsv.gz")
  writeLines("reference bytes", ref)
  sha <- digest::digest(file = ref, algo = "sha256")
  version <- substr(sha, 1L, 12L)
  date <- "2026-01-02"
  jsonlite::write_json(list(date = date, version = version, sha256 = sha),
                       file.path(root, "latest.json"), auto_unbox = TRUE)
  writeLines(c("date\tversion\tmd5", paste(date, version, tools::md5sum(ref), sep = "\t")),
             paste0(ref, ".version.tsv"))
  calls <- character()
  fetch <- function(url, path) {
    calls <<- c(calls, url)
    if (startsWith(url, paste0(web.url, "/")) && endsWith(url, "entrez-reference.tsv.gz")) {
      writeLines("corrupt", path)
    } else {
      stopifnot(file.copy(file.path(root, basename(url)), path))
    }
  }
  local_mocked_bindings(downloadEntrezFile = fetch)
  url <- paste0(web.url, "/reference-failover-test/latest.json")
  cached <- suppressMessages(publishedEntrezReference(url))
  expect_identical(readLines(cached), "reference bytes")
  expect_equal(length(calls), 6L)
  expect_true(startsWith(calls[4L], "https://genekitr-china.oss-cn-shenzhen.aliyuncs.com/"))
  expect_identical(publishedEntrezReference(url), cached)
  expect_equal(length(calls), 6L)
})
