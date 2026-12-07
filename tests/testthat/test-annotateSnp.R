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
  withr::local_options(list(genekitr.annotation_manifest_url = FALSE))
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

test_that("parallel SNP replies retain request order and retry only the failed batch", {
  jobs <- list()
  retries <- list()
  ids <- paste0("rs", seq_len(201))
  mock_reply <- function(id) list(status_code = 200L, content = charToRaw(jsonlite::toJSON(
    list(snpFixture(id, "GRCh38", "19", 44908684L)), auto_unbox = TRUE)))
  limited <- FALSE
  local_mocked_bindings(
    curl_fetch_multi = function(url, handle, pool, done, fail) {
      jobs[[length(jobs) + 1L]] <<- list(done = done, fail = fail)
    },
    multi_run = function(pool) {
      jobs[[3L]]$done(mock_reply("rs201"))
      if (limited) jobs[[2L]]$done(list(status_code = 429L)) else jobs[[2L]]$fail("timeout")
      jobs[[1L]]$done(mock_reply("rs1"))
    },
    .package = "curl"
  )
  local_mocked_bindings(snpJson = function(url, body) {
    retries[[length(retries) + 1L]] <<- body$ids
    list(snpFixture("rs101", "GRCh38", "19", 44908684L))
  })
  records <- querySnpVep(ids, "https://rest.ensembl.org/vep/human/id", "GRCh38")
  expect_identical(names(records), ids)
  expect_identical(names(Filter(length, records)), c("rs1", "rs101", "rs201"))
  expect_identical(retries, list(ids[101:200]))
  jobs <- list()
  limited <- TRUE
  expect_error(querySnpVep(ids, "https://rest.ensembl.org/vep/human/id", "GRCh38"), "HTTP 429")
  expect_length(retries, 1L)
})

test_that("SNP feature rows expand multiple consequences in their original order", {
  rows <- snpResultRow(1L, "rs1", "GRCh38", features = list(
    list(transcript_id = "ENST1", variant_allele = "A", consequence_terms = list("a", "b")),
    list(transcript_id = "ENST2", variant_allele = "T", consequence_terms = list("c"))
  ), feature_type = "transcript")
  expect_identical(rows$transcript, c("ENST1", "ENST1", "ENST2"))
  expect_identical(rows$variant_allele, c("A", "A", "T"))
  expect_identical(rows$consequence, c("a", "b", "c"))
})
