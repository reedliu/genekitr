test_that("genPhewas checks assembly-specific alleles and retains portal coverage", {
  placement <- function(sequence, build, position) {
    list(seq_id = sequence,
         placement_annot = list(seq_id_traits_by_assembly = list(list(
           assembly_name = build, is_chromosome = TRUE, is_top_level = TRUE))),
         alleles = list(list(allele = list(spdi = list(seq_id = sequence,
           position = position, deleted_sequence = "C", inserted_sequence = "T")))))
  }
  requests <- character()
  local_mocked_bindings(curl_fetch_memory = function(url, handle) {
    requests <<- c(requests, url)
    body <- if (endsWith(url, "/174546")) {
      list(refsnp_id = "174546", primary_snapshot_data = list(
        placements_with_allele = list(placement("NC_000011.9", "GRCh37.p13", 99999999),
                                      placement("NC_000011.10", "GRCh38.p14", 61802357))))
    } else if (endsWith(url, "11:100000000-C-T")) {
      list(chrom = "11", pos = 100000000, ref = "C", alt = "T", phenos = list(
        list(phenocode = "a", phenostring = "Trait A", pval = 0.001, beta = 0.1),
        list(phenocode = "b", phenostring = "Trait B", pval = 0.0001, trait_is_bad = TRUE)))
    } else if (endsWith(url, "11:61802358-C-T")) {
      list(variant = list(chr = "11", pos = 61802358, ref = "C", alt = "T"), results = list(
        list(phenocode = "a", phenostring = "Trait A", pval = 0, mlogp = 892.161),
        list(phenocode = "c", phenostring = "Trait C", pval = NULL)))
    } else return(list(status_code = 404L, content = raw()))
    list(status_code = 200L, content = charToRaw(jsonlite::toJSON(body, auto_unbox = TRUE,
                                                               null = "null")))
  }, .package = "curl")

  x <- genPhewas(c(" RS174546 ", "rs174546", "rs999999"), output = "full")
  audit <- attr(x, "queries")
  expect_length(requests, 4L)
  expect_identical(audit$status, c("phenotypes_returned", "partial_p_values", rep("rsid_not_found", 2)))
  expect_equal(audit$reported, c(1, 1, 0, 0))
  expect_equal(audit$source_flagged, c(1, 0, 0, 0))
  expect_equal(audit$p_unavailable, c(0, 1, 0, 0))
  expect_identical(x$p[x$neg_log10_p %in% 892.161], "6.9024e-893")
  expect_true(is.na(x$p[x$status == "p_unavailable"]))
  expect_equal(plotPhewas(x, n = Inf)$data$neg_log10_p, c(3, 892.161))
  expect_error(plotPhewas(x, n = 0), "positive whole number")
})

test_that("genPhewas reports a mismatched response separately from a missing variant", {
  variant <- data.frame(assembly = "GRCh37", chromosome = "11", position = 100,
                        ref = "C", alt = "T", key = "11:100:C:T")
  local_mocked_bindings(phewasRefSnp = function(id) {
    list(rsid = id, variants = variant, status = "resolved")
  }, phewasJson = function(url, refsnp = FALSE) {
    if (grepl("100-C-T", url, fixed = TRUE)) list(chrom = "11", pos = 101, ref = "C", alt = "T")
  })
  expect_warning(x <- genPhewas("rs174546"), "could not be completed")
  expect_identical(x$status, c("source_unavailable", "no_supported_placement"))
  expect_match(attr(x, "queries")$problem[1], "different variant")
})
