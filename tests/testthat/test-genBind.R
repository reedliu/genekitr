test_that("genBind reports peaks, unavailable biosamples and absent target rows", {
  local_mocked_bindings(bindAtlas = function(assembly, regulator, window, snapshot) {
    expect_identical(assembly, "mm10")
    expect_identical(regulator, "Yy1")
    expect_identical(window, 1L)
    list(
      lines = c("Target_genes\tYy1|Average\tSRX1|C2C12\tDRX2|C2C12\tERX3|Muscle_satellite_cells\tSTRING",
                "Tcf4\t20\t60\t0\t0\t", "Id4\t25\t0\t0\t75\t"),
      provenance = list(assembly = assembly)
    )
  })
  expect_message(
    summary <- genBind("Yy1", c("TCF4", "Id4", "Unlisted"),
                       cell = c("C2C12", "Skeletal muscle"), species = "mouse"),
    "listBiosamples(source = 'bind'", fixed = TRUE
  )
  expect_identical(summary$target, rep(c("Tcf4", "Id4", "Unlisted"), each = 2L))
  expect_identical(summary$experiments, c(2L, 0L, 2L, 0L, NA_integer_, NA_integer_))
  expect_identical(summary$with_peak, c(1L, 0L, 0L, 0L, NA_integer_, NA_integer_))
  expect_identical(summary$status, c("peak_reported", "no_experiments", "no_peak_reported",
                                     "no_experiments", "target_not_listed", "target_not_listed"))
  detail <- genBind("Yy1", "Id4", "Muscle satellite cells", "mouse", "full")
  expect_identical(detail$accession, "ERX3")
  expect_identical(detail$score, 75)
  partial <- suppressMessages(genBind("Yy1", "Id4", "satellite", "mouse", "full"))
  expect_identical(partial, detail)
  catalogue <- listBiosamples("satellite", "bind", org = "mouse", id = "Yy1")
  expect_identical(catalogue$name, "Muscle_satellite_cells")
  expect_identical(attr(detail, "provenance")$assembly, "mm10")
  expect_equal(nrow(suppressMessages(genBind("Yy1", "Id4", "Unknown cell", "mouse", "full"))), 0L)
  expect_error(genBind("../Yy1", "Id4"), "gene symbols")
})

test_that("genBind downloads and caches the requested TSS window", {
  local_mocked_bindings(bindMirrorManifest = function(...) NULL)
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
  check(10)
  check(1)
  check(5)
  check(10)
  expect_identical(basename(urls), c("TESTTF.1.tsv", "TESTTF.5.tsv", "TESTTF.10.tsv"))
  for (invalid in list(NA, Inf, 2, 1.5, 1 + 0i, "5", c(1, 5), matrix(1), NULL)) {
    expect_error(genBind("TESTTF", "TESTGENE", window = invalid), "Choose 'window' in kb")
  }
  expect_length(urls, 3L)
})

test_that("genBind verifies mirror downloads and uses the source for damaged tables", {
  archive <- tempfile(fileext = ".gz")
  connection <- gzfile(archive, "wt")
  writeLines(c("Target_genes\tMIRRORTF|Average\tSRX1|A549", "TESTGENE\t8\t8"), connection)
  close(connection)
  withr::defer(unlink(archive))
  entry <- list(sha256 = digest::digest(archive, algo = "sha256", file = TRUE),
                raw_sha256 = paste(rep("a", 64L), collapse = ""), bytes = file.size(archive))
  local_mocked_bindings(bindMirrorManifest = function(base) {
    list(version = "12866e053ee3", date = "2026-12-04",
         entries = list(hg38 = list(MIRRORTF = entry, DAMAGEDTF = entry)))
  })
  urls <- character()
  local_mocked_bindings(curl_fetch_disk = function(url, path, handle) {
    urls <<- c(urls, url)
    if (grepl("/DAMAGEDTF/", url, fixed = TRUE)) {
      writeBin(raw(entry$bytes), path)
    } else if (endsWith(url, ".gz")) {
      file.copy(archive, path)
    } else {
      regulator <- sub("\\.1\\.tsv$", "", basename(url))
      writeLines(c(paste0("Target_genes\t", regulator, "|Average\tSRX1|A549"), "TESTGENE\t5\t5"), path)
    }
    list(status_code = 200L)
  }, .package = "curl")
  mirrored <- genBind("MIRRORTF", "TESTGENE", output = "full")
  expect_identical(mirrored$score, 8)
  expect_identical(attr(mirrored, "provenance")$snapshot_version, "12866e053ee3")
  expect_identical(attr(mirrored, "provenance")$sha256, entry$raw_sha256)
  fallback <- genBind("DAMAGEDTF", "TESTGENE", output = "full")
  expect_identical(fallback$score, 5)
  expect_null(attr(fallback, "provenance")$snapshot_version)
  expect_length(urls, 4L)
  expect_match(urls[3L], "oss-cn-shenzhen.aliyuncs.com", fixed = TRUE)
  expect_match(urls[4L], "chip-atlas.dbcls.jp", fixed = TRUE)
  live <- genBind("MIRRORTF", "TESTGENE", output = "full", snapshot = FALSE)
  expect_identical(live$score, 5)
  expect_null(attr(live, "provenance")$snapshot_version)
  expect_identical(genBind("MIRRORTF", "TESTGENE", output = "full"), mirrored)
  expect_length(urls, 5L)
})

test_that("project evidence deduplicates experiments and retains missing mappings", {
  experiments <- paste0("SRX", 1001:1004)
  local_mocked_bindings(
    bindAtlas = function(assembly, regulator, window, snapshot) {
      header <- paste(c("Target_genes", "TP53|Average", paste0(experiments, "|HCT_116")), collapse = "\t")
      list(lines = c(header, "CDKN1A\t20\t50\t30\t0\t25"), provenance = list())
    }
  )
  requests <- 0L
  local_mocked_bindings(curl_fetch_memory = function(url, handle) {
    requests <<- requests + 1L
    header <- "run_accession\texperiment_accession\tstudy_accession"
    lines <- c(header, "SRR11\tSRX1001\tPRJNA111", "SRR12\tSRX1001\tPRJNA111",
               "SRR13\tSRX1002\tPRJNA111", "SRR14\tSRX1003\tPRJNA112")
    list(status_code = 200L, content = charToRaw(paste(lines, collapse = "\n")))
  }, .package = "curl")
  x <- genBind("TP53", "CDKN1A", "HCT 116")
  expect_false("projects" %in% names(x))
  expect_identical(requests, 0L)
  x <- genBind("TP53", "CDKN1A", "HCT 116", projects = TRUE)
  expect_equal(x[c("experiments", "with_peak", "unmapped_experiments", "projects", "projects_with_peak")],
               data.frame(experiments = 4L, with_peak = 3L, unmapped_experiments = 1L,
                          projects = 2L, projects_with_peak = 1L))
  detail <- genBind("TP53", "CDKN1A", "HCT 116", output = "full", window = 5, projects = TRUE)
  expect_identical(detail$bioproject, c("PRJNA111", "PRJNA111", "PRJNA112", NA_character_))
  expect_identical(requests, 1L)
})

test_that("temporary metadata failure leaves peak results and can be retried", {
  local_mocked_bindings(bindAtlas = function(assembly, regulator, window, snapshot) {
    list(lines = c("Target_genes\tYy1|Average\tSRX2101|C2C12", "Tcf4\t30\t30"))
  })
  status <- 503L
  local_mocked_bindings(curl_fetch_memory = function(url, handle) {
    list(status_code = status,
         content = charToRaw("run_accession\texperiment_accession\tstudy_accession\nSRR21\tSRX2101\tPRJNA123"))
  }, .package = "curl")
  expect_message(x <- genBind("Yy1", "Tcf4", "C2C12", "mouse", projects = TRUE), "incomplete")
  expect_identical(x$with_peak, 1L)
  expect_identical(x$projects_with_peak, NA_integer_)
  expect_identical(x$unmapped_experiments, 1L)
  status <- 200L
  x <- genBind("Yy1", "Tcf4", "C2C12", "mouse", projects = TRUE)
  expect_identical(x$projects_with_peak, 1L)
  expect_identical(x$unmapped_experiments, 0L)
})
