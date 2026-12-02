snpFixture <- function(id, assembly, chr, start) {
  list(input = id, assembly_name = assembly, seq_region_name = chr,
       start = start, end = start, allele_string = "T/C/G",
       colocated_variants = list(list(id = id)),
       transcript_consequences = list(
         list(variant_allele = "C", gene_symbol = "APOE", gene_id = "ENSG00000130203",
              transcript_id = "ENST1", consequence_terms = list("missense_variant")),
         list(variant_allele = "C", gene_symbol = "APOE", gene_id = "ENSG00000130203",
              transcript_id = "ENST2", consequence_terms = list("missense_variant")),
         list(variant_allele = "G", gene_symbol = "APOE", gene_id = "ENSG00000130203",
              transcript_id = "ENST1", consequence_terms = list("stop_gained"))
       ))
}

test_that("genInfo routes lowercase rsIDs while retaining gene symbols such as RS1", {
  skip_if_not("package:genekitr" %in% search())
  skip_if_not(exists("local_mocked_bindings", asNamespace("testthat"), inherits = FALSE))
  testthat::local_mocked_bindings(
    snpJson = function(url, body = NULL, allow_missing = FALSE) {
      if (endsWith(url, "/info/data")) return(list(releases = list(116L)))
      if (endsWith(url, "/630496")) return(list(merged_snapshot_data = list(merged_into = list("429358"))))
      if (endsWith(url, "/429358")) return(list(primary_snapshot_data = list()))
      if (endsWith(url, "/123456789")) return(list(withdrawn_snapshot_data = list()))
      if (endsWith(url, "/999999999999")) return(NULL)
      expect_true(endsWith(url, "/vep/human/id"))
      if ("rs429358" %in% body$ids) {
        return(list(snpFixture("rs429358", "GRCh38", "19", 44908684L)))
      }
      list()
    },
    sharedAnnotationURL = function(...) NULL,
    speciesAnnotation = function(...) NULL,
    legacyGenInfo = function(id, ...) data.frame(input_id = id, symbol = id),
    .package = "genekitr"
  )
  withr::local_envvar(c(R_USER_CACHE_DIR = tempfile()))
  ids <- c(" rs630496 ", "rs429358", "rs123456789", "rs999999999999", NA, "rs630496")
  result <- genInfo(ids, unique = TRUE)
  expect_identical(result$input_row, c(1L, 1L, 2L, 2L, 3L, 4L, 5L, 6L, 6L))
  expect_identical(result$input_rsid, ids[result$input_row])
  expect_identical(result$rsid[1:2], rep("rs429358", 2))
  expect_identical(result$variant_allele[1:2], c("C", "G"))
  expect_identical(result$consequence[1:2], c("missense_variant", "stop_gained"))
  expect_identical(result$status[5:7], c("withdrawn", "not_found", "invalid_id"))
  expect_false("transcript" %in% names(result))
  detailed <- genInfo(ids, keepNA = FALSE, fields = "all")
  expect_identical(detailed$transcript, rep(c("ENST1", "ENST2", "ENST1"), 3))
  expect_identical(genInfo("RS1")$symbol, "RS1")
  expect_error(genInfo(c("RS1", "rs429358")), "separate genInfo")
})

test_that("merged IDs are requeried on the correct assembly and cached independently", {
  skip_if_not("package:genekitr" %in% search())
  skip_if_not(exists("local_mocked_bindings", asNamespace("testthat"), inherits = FALSE))
  calls <- character()
  testthat::local_mocked_bindings(
    snpJson = function(url, body = NULL, allow_missing = FALSE) {
      if (endsWith(url, "/info/data")) return(list(releases = list(116L)))
      if (endsWith(url, "/630496")) return(list(merged_snapshot_data = list(merged_into = list("429358"))))
      if (endsWith(url, "/429358")) return(list(primary_snapshot_data = list()))
      calls <<- c(calls, body$ids)
      if ("rs429358" %in% body$ids && grepl("grch37.rest", url, fixed = TRUE)) {
        return(list(snpFixture("rs429358", "GRCh37", "19", 45411941L)))
      }
      if ("rs13475749" %in% body$ids && endsWith(url, "/vep/mouse/id")) {
        return(list(snpFixture("rs13475749", "GRCm39", "1", 19294585L)))
      }
      list()
    },
    .package = "genekitr"
  )
  cache <- withr::local_tempdir()
  human <- annotateSnp("rs630496", cache, hgVersion = "v19")
  expect_equal(human$start, rep(45411941L, 3))
  expect_identical(human$assembly, rep("GRCh37", 3))
  expect_identical(calls, c("rs630496", "rs429358"))
  expect_identical(annotateSnp("rs630496", cache, hgVersion = "v19"), human)
  expect_identical(calls, c("rs630496", "rs429358"))
  mouse <- annotateSnp("rs13475749", cache, org = "mouse")
  expect_equal(mouse$start, rep(19294585L, 3))
  expect_identical(mouse$assembly, rep("GRCm39", 3))
  expect_error(annotateSnp("rs13475749", cache, org = "mouse", hgVersion = "v19"), "human SNPs only")
  expect_error(genInfo("rs429358", org = "rat"), "available for human and mouse")
})

test_that("the pilot preserves rsID rows and labels valid IDs outside its scope", {
  skip_if_not(exists("local_mocked_bindings", asNamespace("testthat"), inherits = FALSE))
  skip_if_not(requireNamespace("genekitr", quietly = TRUE))
  rows <- genekitr:::snpResultRow(1L, "rs630496", "GRCh38", current = "rs429358",
    variant = list(start = 44908684L, end = 44908684L), release = 116L)
  testthat::local_mocked_bindings(
    loadSnpPilot = function(assembly) {
      expect_identical(assembly, "GRCh38")
      list(table = rows[setdiff(names(rows), "input_row")],
           rows = list(rs630496 = 1L), version = list(ensembl_release = 116L))
    },
    snpJson = function(...) stop("Upstream request attempted"),
    .package = "genekitr"
  )
  withr::local_options(genekitr.snp_pilot = TRUE)
  ids <- c("rs630496", "rs1", " rs630496 ", NA)
  result <- genekitr::genInfo(ids)
  expect_identical(result$input_row, seq_along(ids))
  expect_identical(result$input_rsid, ids)
  expect_identical(result$status, c("annotated", "not_covered", "annotated", "invalid_id"))
  expect_identical(genekitr::genInfo(ids, keepNA = FALSE)$input_row, c(1L, 3L))
})

test_that("the private gateway is queried only for misses when the public pilot is enabled", {
  skip_if_not(exists("local_mocked_bindings", asNamespace("testthat"), inherits = FALSE))
  skip_if_not(requireNamespace("genekitr", quietly = TRUE))
  withr::local_options(genekitr.snp_pilot = TRUE,
                      genekitr.snp_gateway_url = "https://gateway.example")
  fixture <- genekitr:::snpResultRow
  testthat::local_mocked_bindings(
    querySnpPilot = function(id, assembly) rbind(
      fixture(1L, id[1L], assembly, "rs1", release = 116L),
      fixture(2L, id[2L], assembly, release = 116L, status = "not_covered"),
      fixture(3L, id[3L], assembly, "rs1", release = 116L)
    ),
    querySnpGateway = function(id, assembly, url) {
      expect_identical(id, "rs2")
      fixture(1L, id, assembly, "rs2", release = 116L)
    },
    .package = "genekitr"
  )
  result <- genekitr::genInfo(c("rs1", "rs2", "rs1"))
  expect_identical(result$input_row, 1:3)
  expect_identical(result$rsid, c("rs1", "rs2", "rs1"))
})

test_that("an outdated cached shard is refreshed after an uncovered SNP query", {
  skip_if_not(exists("local_mocked_bindings", asNamespace("testthat"), inherits = FALSE))
  skip_if_not(requireNamespace("genekitr", quietly = TRUE))
  url <- "https://gateway.example"
  withr::local_envvar(c(R_USER_CACHE_DIR = withr::local_tempdir()))
  withr::local_options(genekitr.snp_gateway_url = url, genekitr.snp_pilot = FALSE)
  shard_key <- function(id) substr(digest::digest(id, algo = "sha256", serialize = FALSE), 1L, 2L)
  candidates <- paste0("rs", seq_len(257L))
  keys <- vapply(candidates, shard_key, character(1))
  key <- keys[anyDuplicated(keys)]
  ids <- candidates[keys == key][1:2]
  fixture <- genekitr:::snpResultRow
  row <- function(id) fixture(1L, id, "GRCh38", id, release = 116L)[-1]
  artifact <- function(ids, version) {
    path <- tempfile(fileext = ".fst")
    on.exit(unlink(path))
    fst::write_fst(do.call(rbind, lapply(ids, row)), path)
    contents <- readBin(path, "raw", n = file.size(path))
    list(
      contents = jsonlite::base64_enc(contents),
      manifest = list(schema = 1L, assembly = "GRCh38", version = strrep(version, 64L),
        ensembl_release = 116L, coverage = "pilot", shards = setNames(list(list(
          bytes = length(contents), sha256 = digest::digest(contents, algo = "sha256", serialize = FALSE)
        )), key))
    )
  }

  release <- artifact(ids[1L], "a")
  requests <- 0L
  testthat::local_mocked_bindings(
    fetchSnpGateway = function(url, assembly, request = NULL) {
      requests <<- requests + 1L
      if (is.null(request)) return(release$manifest)
      list(shards = setNames(list(release$contents), key))
    },
    .package = "genekitr"
  )
  expect_equal(genekitr::genInfo(ids[1L])$status, "annotated")
  expect_equal(requests, 2L)
  manifest_path <- list.files(tools::R_user_dir("genekitr", "cache"), pattern = "^latest[.]json$",
                              full.names = TRUE, recursive = TRUE)
  Sys.setFileTime(manifest_path, Sys.time() - 25 * 3600)
  expect_equal(genekitr::genInfo(ids[1L])$status, "annotated")
  expect_equal(requests, 2L)
  release <- artifact(ids, "b")
  expect_equal(genekitr::genInfo(ids)$status, rep("annotated", 2L))
  expect_equal(requests, 5L)
  expect_equal(genekitr::genInfo(ids)$status, rep("annotated", 2L))
  expect_equal(requests, 5L)
})
