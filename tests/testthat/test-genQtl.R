test_that("genQtl ranks across pages and preserves tissue and allele evidence", {
  association <- function(rsid, variant, p, nes) data.frame(
    gencodeId = "ENSG00000149485.18", tissueSiteDetailId = "Liver",
    variantId = variant, snpId = rsid, pValue = p, nes = nes
  )
  early <- association("rs174548", "chr11_61803876_C_G_b38", 1e-6, -0.42)
  late <- association("rs174546", "chr11_61802358_C_T_b38", 1e-9, -0.38)
  local_mocked_bindings(
    contextGtexGene = function(gene_id) data.frame(gencodeId = "ENSG00000149485.18", geneSymbol = "FADS1"),
    contextJson = function(url, query) {
      page <- as.integer(query[["page"]])
      counts <- 1L
      stopifnot(query[["datasetId"]] == "gtex_v8")
      if (endsWith(url, "dataset/tissueSiteDetail")) {
        rows <- data.frame(tissueSiteDetailId = c("Liver", "Whole_Blood"),
                           tissueSiteDetail = c("Liver", "Whole Blood"))
      } else if (endsWith(url, "expression/medianGeneExpression")) {
        rows <- data.frame(tissueSiteDetailId = c("Liver", "Whole_Blood"),
                           median = c(8.98, 1.87), gencodeId = "ENSG00000149485.18", unit = "TPM")
      } else if (endsWith(url, "dataset/variant")) {
        rows <- late[c("snpId", "variantId")]
      } else if ("variantId" %in% names(query)) {
        rows <- late
      } else {
        counts <- 2L
        rows <- list(early, late)[[page + 1L]]
      }
      list(data = rows, paging_info = list(numberOfPages = counts, page = page,
                                            totalNumberOfItems = if (counts == 2L) 2L else nrow(rows)))
    }
  )
  x <- genQtl("FADS1", c("Whole Blood", "Liver", "Whole_Blood"), n = 1, output = "full")
  expect_identical(x$tissue, c("Whole Blood", "Liver"))
  expect_identical(x$rsid, c(NA_character_, "rs174546"))
  expect_identical(x$effect_allele, c(NA_character_, "T"))
  expect_identical(x$status, c("no_significant_record", "significant_record"))
  expect_equal(x$median_tpm, c(1.87, 8.98))
  exact <- genQtl("FADS1", c("Liver", "Whole Blood"), rsid = "rs174546", output = "full")
  expect_identical(exact$variant, rep(late$variantId, 2L))
  expect_equal(exact$nes, c(-0.38, NA_real_))
  expect_error(genQtl("FADS1", "unknown tissue"), "Unknown GTEx v8 tissue")
})

test_that("genQtl checks that a paginated result is complete", {
  local_mocked_bindings(contextJson = function(...) list(
    data = data.frame(x = 1L), paging_info = list(page = 0L, numberOfPages = 1L, totalNumberOfItems = 2L)
  ))
  expect_error(qtlGtexRows("example"), "incomplete results")
})
