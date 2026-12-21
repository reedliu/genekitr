test_published_cache <- function(shared) {
  resolve <- if ("genekitr" %in% loadedNamespaces()) {
    getFromNamespace("publishedEntrezReference", "genekitr")
  } else {
    publishedEntrezReference
  }

  root <- tempfile("genekitr-entrez-test-")
  dir.create(root)
  old_cache <- Sys.getenv("R_USER_CACHE_DIR", unset = NA_character_)
  Sys.setenv(R_USER_CACHE_DIR = file.path(root, "cache"))
  on.exit({
    if (is.na(old_cache)) Sys.unsetenv("R_USER_CACHE_DIR") else
      Sys.setenv(R_USER_CACHE_DIR = old_cache)
    unlink(root, recursive = TRUE)
  })

  ref <- file.path(root, "entrez-reference.tsv.gz")
  writeLines("known reference bytes", ref)
  index <- list(date = "2026-12-01", version = "",
                sha256 = digest::digest(file = ref, algo = "sha256"))
  index$version <- substr(index$sha256, 1L, 12L)
  info <- file.path(root, "gene-info.tsv.gz")
  if (shared) {
    writeLines("known gene information bytes", info)
    index$gene_info_sha256 <- digest::digest(file = info, algo = "sha256")
  }
  jsonlite::write_json(index, file.path(root, "latest.json"), auto_unbox = TRUE)
  writeLines(c("date\tversion\tmd5",
               paste(index$date, index$version, unname(tools::md5sum(ref)), sep = "\t")),
             paste0(ref, ".version.tsv"))

  url <- "https://genekitr-test.invalid/latest.json"
  downloaded <- character()
  offline <- FALSE
  corrupt <- FALSE
  newResolver <- function() {
    resolver <- resolve
    dependencies <- new.env(parent = environment(resolve))
    dependencies$active <- NULL
    dependencies$downloadEntrezFile <- function(url, path) {
      downloaded <<- c(downloaded, url)
      if (offline) stop("Simulated offline session")
      if (corrupt && basename(url) == basename(if (shared) info else ref)) {
        writeLines("damaged download", path)
      } else {
        stopifnot(file.copy(file.path(root, basename(url)), path))
      }
    }
    environment(resolver) <- dependencies
    resolver
  }

  resolver <- newResolver()
  first <- suppressMessages(resolver(url, require_info = shared))
  expect_equal(length(downloaded), if (shared) 4L else 3L)
  expect_identical(resolver(url, require_info = shared), first)
  expect_equal(length(downloaded), if (shared) 4L else 3L)

  writeLines("damaged cache", if (shared) file.path(dirname(first), basename(info)) else first)
  corrupt <- TRUE
  expect_error(suppressMessages(resolver(url, require_info = shared)), "checksum failed")
  corrupt <- FALSE
  repaired <- suppressMessages(resolver(url, require_info = shared))
  expect_false(identical(repaired, first))
  expect_identical(digest::digest(file = repaired, algo = "sha256"), index$sha256)

  downloaded <- character()
  expect_identical(newResolver()(url, require_info = shared), repaired)
  expect_identical(downloaded, url)
  offline <- TRUE
  expect_message(offline_ref <- newResolver()(url, require_info = shared), "Using a verified cached version")
  expect_identical(offline_ref, repaired)
}

test_that("published Entrez references verify, reuse and repair the disk cache", {
  test_published_cache(FALSE)
})

test_that("shared annotations verify, reuse and repair the complete bundle", {
  test_published_cache(TRUE)
})

test_that("temporary Entrez download errors retry and permanent errors stop", {
  path <- tempfile()
  on.exit(unlink(path))
  calls <- 0L
  statuses <- c(503L, 200L, 404L)
  local_mocked_bindings(curl_fetch_disk = function(url, destfile, handle) {
    expect_false(file.exists(destfile))
    calls <<- calls + 1L
    writeLines(if (statuses[calls] == 200L) "complete" else "partial", destfile)
    list(status_code = statuses[calls])
  }, .package = "curl")
  url <- "https://genekitr-test.invalid/latest.json"
  downloadEntrezFile(url, path)
  expect_identical(readLines(path), "complete")
  expect_identical(calls, 2L)
  unlink(path)
  expect_error(downloadEntrezFile(url, path), "HTTP 404")
  expect_identical(calls, 3L)
  expect_false(file.exists(path))
})
