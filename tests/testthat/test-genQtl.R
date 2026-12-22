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
  expect_message(alias <- genQtl("FADS1", c("liver", "blood"), rsid = "rs174546", output = "full"),
                 "matched.*Whole Blood")
  expect_identical(alias, exact)
})

test_that("genQtl lists tissues and helps resolve partial or misspelled names", {
  tissues <- data.frame(
    tissueSiteDetailId = c("Liver", "Brain_Cortex", "Brain_Hippocampus", "Whole_Blood", "Bladder"),
    tissueSiteDetail = c("Liver", "Brain - Cortex", "Brain - Hippocampus", "Whole Blood", "Bladder"),
    hasEGenes = c(TRUE, TRUE, TRUE, TRUE, FALSE)
  )
  local_mocked_bindings(
    qtlGtexRows = function(endpoint, ...) {
      stopifnot(endpoint == "dataset/tissueSiteDetail")
      tissues
    },
    contextGtexGene = function(...) stop("Listing tissues needs no gene lookup.")
  )
  expect_message(catalogue <- genQtl(), "GTEx v8 tissues")
  expect_named(catalogue, c("tissue", "tissue_id"))
  expect_identical(catalogue$tissue, head(tissues$tissueSiteDetail, 4L))
  expect_identical(suppressMessages(genQtl(org = "human")), catalogue)
  expect_error(genQtl(org = "mouse"), "human")
  expect_error(genQtl("Fads1", "Liver", org = "mouse"), "human")
  expect_message(hit <- qtlMatchTissues(c("hippocampus", "WHOLE-BLOOD"), tissues), "matched.*Brain - Hippocampus")
  expect_identical(hit$tissueSiteDetailId, c("Brain_Hippocampus", "Whole_Blood"))
  expect_error(qtlMatchTissues("brain", tissues), "  Brain - Cortex\n  Brain - Hippocampus", fixed = TRUE)
  expect_error(qtlMatchTissues("livre", tissues), "Did you mean Liver", fixed = TRUE)
})

test_that("genQtl comparison matches alleles and retains unreported tissue pairs", {
  shared <- "chr11_10_C_T_b38"
  second_allele <- "chr11_10_C_G_b38"
  variants <- data.frame(gencodeId = "ENSG00000149485.18",
    tissueSiteDetailId = c("Liver", "Whole_Blood", "Liver"),
    variantId = c(shared, shared, second_allele), snpId = "rs174546",
    pValue = c(1e-4, 1e-3, 1e-12), nes = c(-0.4, 0.2, 0.8))
  local_mocked_bindings(
    contextGtexGene = function(...) data.frame(gencodeId = "ENSG00000149485.18", geneSymbol = "FADS1"),
    qtlGtexRows = function(endpoint, query = NULL) {
      switch(endpoint,
        "dataset/tissueSiteDetail" = data.frame(tissueSiteDetailId = c("Liver", "Whole_Blood"),
                                               tissueSiteDetail = c("Liver", "Whole Blood")),
        "expression/medianGeneExpression" = data.frame(),
        "dataset/variant" = unique(variants[c("snpId", "variantId")]),
        "association/singleTissueEqtl" = variants)
    }
  )
  x <- genQtl("FADS1", c("Liver", "Whole Blood"), n = 1, output = "compare")
  expect_identical(x$variant, rep(shared, 2L))
  expect_equal(x$nes, c(-0.4, 0.2))
  y <- genQtl("FADS1", c("Liver", "Whole Blood"), output = "compare")
  expect_identical(y$variant, rep(c(shared, second_allele), each = 2L))
  expect_identical(y$rsid, rep("rs174546", 4L))
  expect_identical(y$effect_allele, c("T", "T", "G", "G"))
  expect_equal(y$nes, c(-0.4, 0.2, 0.8, NA_real_))
  expect_true(is.na(y$p[4L]))
  expect_identical(y$status[4L], "no_significant_record")
  exact <- genQtl("FADS1", c("Liver", "Whole Blood"), rsid = "rs174546", n = 1, output = "compare")
  expect_identical(exact, y)
  expect_no_warning(ggplot2::ggplot_build(plotQtl(y)))
  expect_no_warning(ggplot2::ggplot_build(plotQtl(y, type = "locus")))
})

test_that("genQtl checks that a paginated result is complete", {
  local_mocked_bindings(contextJson = function(...) list(
    data = data.frame(x = 1L), paging_info = list(page = 0L, numberOfPages = 1L, totalNumberOfItems = 2L)
  ))
  expect_error(qtlGtexRows("example"), "incomplete results")
})

test_that("genotype expression preserves dosage pairing and allele order", {
  variant <- "chr11_61802358_C_T_b38"
  gene_id <- "ENSG00000149485.18"
  records <- list(gencodeId = gene_id, variantId = variant, tissueSiteDetailId = "Liver",
                  data = c(-0.5, 1.1, 0.2, -0.3), genotypes = c(2L, 0L, 1L, 2L),
                  homoRefCount = 1L, hetCount = 1L, homoAltCount = 2L,
                  nes = -0.4, pValue = 1e-6)
  local_mocked_bindings(
    contextGtexGene = function(...) data.frame(gencodeId = gene_id, geneSymbol = "FADS1"),
    qtlGtexRows = function(endpoint, query = NULL) switch(endpoint,
      "dataset/tissueSiteDetail" = data.frame(tissueSiteDetailId = "Liver", tissueSiteDetail = "Liver"),
      "dataset/variant" = data.frame(snpId = "rs174546", variantId = variant)),
    contextJson = function(url, query) {
      expect_true(endsWith(url, "association/dyneqtl"))
      expect_identical(query[["datasetId"]], "gtex_v8")
      records
    }
  )
  x <- genQtl("FADS1", "Liver", rsid = "rs174546", output = "genotype")
  expect_identical(x$genotype, c("T/T", "C/C", "C/T", "T/T"))
  expect_identical(x$expression, records$data)
  expect_identical(attr(x, "association")$nes, -0.4)
  expect_no_warning(ggplot2::ggplot_build(plotQtl(x)))
  records$homoAltCount <- 1L
  expect_error(genQtl("FADS1", "Liver", rsid = "rs174546", output = "genotype"),
               "unexpected genotype-expression records")
})

test_that("plotQtl reads previously saved mouse linkage tables", {
  x <- data.frame(gene = "Fads1", tissue = "Liver", transcript = c("T1", "T2"),
                  peak_marker = c("marker1", NA_character_), lrs = c(16, NA),
                  peak_location = c("same_chromosome", "no_peak_reported"))
  expect_no_warning(ggplot2::ggplot_build(plotQtl(x)))
})
