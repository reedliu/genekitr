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
  expect_message(mouse <- genQtl(org = "mouse"), "GeneNetwork BXD eQTL tissue")
  expect_identical(mouse$tissue, "Liver")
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

test_that("mouse genQtl preserves transcript-specific BXD linkage evidence", {
  traits <- data.frame(
    gene = c("Fads1", "Fads1", "Fads2"),
    transcript = c("ENSMUST00000010807", "ENSMUST00000010808", "ENSMUST00000025567"),
    peak_marker = c("rsm10000014140", NA_character_, "rsm10000003463"),
    lrs = c(16.16, NA, 10.19), additive = c(0.184, NA, 0.197),
    mean_log2_rpkm = c(7.24, 7.1, 7.56), gene_chr = "19",
    gene_mb = c(10.18, 10.18, 10.06), marker_chr = c("19", NA, "6"),
    marker_mb = c(32.43, NA, 111.14)
  )
  local_mocked_bindings(qtlBxdReference = function() {
    list(traits = traits, provenance = list(dataset = "NIA-AgBXD-Liv_CD-rna-seq-0818"))
  })
  x <- genQtl("fads1", "Liver", org = "mouse", n = Inf, output = "full")
  expect_identical(x$transcript, traits$transcript[1:2])
  expect_identical(x$status, c("peak_reported", "no_peak_reported"))
  expect_equal(x$marker_mb, c(32.43, NA))
  expect_identical(x$peak_location, c("same_chromosome", "no_peak_reported"))
  expect_equal(x$distance_mb, c(22.25, NA_real_))
  different <- genQtl("Fads2", "Liver", org = "mouse")
  expect_identical(different$peak_location, "different_chromosomes")
  expect_true(is.na(different$distance_mb))
  expect_no_warning(ggplot2::ggplot_build(plotQtl(x)))
  expect_identical(attr(x, "provenance")$dataset, "NIA-AgBXD-Liv_CD-rna-seq-0818")
  one <- genQtl("ENSMUST00000010807.1", "liver", org = "mouse")
  expect_identical(one$peak_marker, "rsm10000014140")
  expect_error(genQtl("Fads1", "Brain", org = "mouse"), "covers 'Liver'")
  expect_error(genQtl("Fads1", "Liver", rsid = "rs174546", org = "mouse"), "human GTEx")
})

test_that("mouse BXD queries handle authentication and reuse downloaded traits", {
  withr::local_envvar(R_USER_CACHE_DIR = withr::local_tempdir(), GENENETWORK_TOKEN = NA)
  expect_error(qtlBxdReference(), "Set GENENETWORK_TOKEN")
  withr::local_envvar(GENENETWORK_TOKEN = "synthetic-test-token")
  status <- 401L
  requests <- 0L
  local_mocked_bindings(curl_fetch_disk = function(url, path, handle) {
    requests <<- requests + 1L
    expect_match(url, "^https://genenetwork[.]org/api/v_pre1/traits/")
    if (status == 200L) {
      jsonlite::write_json(data.frame(Symbol = "Example", Name = "ENSMUST00001",
        Locus = "marker", LRS = 14, Additive = 0.2, Mean = 1.5, Chr = "1", Mb = 2,
        `Peak Chr` = "1", `Peak Mb` = 2.5, check.names = FALSE), path)
    }
    list(status_code = status)
  }, .package = "curl")
  expect_error(suppressMessages(qtlBxdReference()), "denied access [(]HTTP 401[)]")
  status <- 200L
  value <- suppressMessages(qtlBxdReference())
  expect_identical(value$traits$gene, "Example")
  withr::local_envvar(GENENETWORK_TOKEN = NA)
  expect_identical(qtlBxdReference(), value)
  expect_equal(requests, 2L)
})
