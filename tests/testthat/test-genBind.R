test_that("genBind reports peaks, unavailable biosamples and absent target rows", {
  local_mocked_bindings(bindAtlas = function(assembly, regulator, window) {
    expect_identical(assembly, "mm10")
    expect_identical(regulator, "Yy1")
    expect_identical(window, 1L)
    list(
      lines = c("Target_genes\tYy1|Average\tSRX1|C2C12\tDRX2|C2C12\tERX3|Muscle_satellite_cells\tSTRING",
                "Tcf4\t20\t60\t0\t0\t", "Id4\t25\t0\t0\t75\t"),
      provenance = list(assembly = assembly)
    )
  })
  summary <- genBind("Yy1", c("TCF4", "Id4", "Unlisted"),
                     cell = c("C2C12", "Skeletal muscle"), species = "mouse")
  expect_identical(summary$target, rep(c("Tcf4", "Id4", "Unlisted"), each = 2L))
  expect_identical(summary$experiments, c(2L, 0L, 2L, 0L, NA_integer_, NA_integer_))
  expect_identical(summary$with_peak, c(1L, 0L, 0L, 0L, NA_integer_, NA_integer_))
  expect_identical(summary$status, c("peak_reported", "no_experiments", "no_peak_reported",
                                     "no_experiments", "target_not_listed", "target_not_listed"))
  detail <- genBind("Yy1", "Id4", "Muscle satellite cells", "mouse", "full")
  expect_identical(detail$accession, "ERX3")
  expect_identical(detail$score, 75)
  expect_identical(attr(detail, "provenance")$assembly, "mm10")
  expect_equal(nrow(genBind("Yy1", "Id4", "Unknown cell", "mouse", "full")), 0L)
  expect_error(genBind("../Yy1", "Id4"), "gene symbols")
})

test_that("genBind downloads and caches the requested TSS window", {
  urls <- character()
  local_mocked_bindings(curl_fetch_disk = function(url, path, handle) {
    urls <<- c(urls, url)
    window <- as.integer(sub(".*\\.([0-9]+)\\.tsv$", "\\1", url))
    writeLines(c("Target_genes\tTESTTF|Average\tSRX1|A549",
                 paste("TESTGENE", window, window, sep = "\t")), path)
    list(status_code = 200L)
  }, .package = "curl")
  check <- function(window) {
    x <- genBind("TESTTF", "TESTGENE", output = "full", window = window)
    expect_equal(x$score, window)
    expect_identical(attr(x, "provenance")$tss_kb, as.integer(window))
    expect_match(attr(x, "provenance")$source_url, paste0(".", window, ".tsv"), fixed = TRUE)
  }
  check(1)
  check(5)
  check(1)
  check(10)
  expect_identical(basename(urls), c("TESTTF.1.tsv", "TESTTF.5.tsv", "TESTTF.10.tsv"))
  for (invalid in list(NA, Inf, 2, 1.5, 1 + 0i, "5", c(1, 5), matrix(1), NULL)) {
    expect_error(genBind("TESTTF", "TESTGENE", window = invalid), "Choose 'window' in kb")
  }
  expect_length(urls, 3L)
})
