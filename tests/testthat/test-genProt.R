test_that("CPTAC joins by sample and patient and keeps missing values", {
  cohort <- "luad_cptac_2020"
  samples <- data.frame(sampleId = c("S1", "S2", "S3"), patientId = c("P1", "P1", "P2"),
                        sampleType = c("Primary", "Metastatic", "Primary"))
  protein_profile <- paste0(cohort, "_protein_quantification")
  protein <- data.frame(sampleId = c("S3", "S1"), patientId = c("P2", "P1"),
                        entrezGeneId = 29126L, molecularProfileId = protein_profile, value = c(-1, 0))
  local_mocked_bindings(
    contextJson = function(...) samples,
    exprPortalPost = function(path, payload, query = NULL) {
      if (path == "genes/fetch") {
        return(data.frame(entrezGeneId = c(CD274 = 29126L, INS = 3630L)[payload],
                          hugoGeneSymbol = as.character(payload)))
      }
      if (grepl(protein_profile, path, fixed = TRUE)) return(protein)
      data.frame(sampleId = c("S2", "S1", "S3"), patientId = c("P1", "P1", "P2"),
                 entrezGeneId = 29126L, molecularProfileId = paste0(cohort, "_mrna"), value = c(3, 5, 2))
    }
  )
  x <- suppressMessages(genProt(c("cd274", "INS")))
  expect_identical(x$gene, rep(c("CD274", "INS"), each = 3))
  expect_identical(x$protein, c(0, NA, -1, NA, NA, NA))
  expect_identical(x$rna, c(5, 3, 2, NA, NA, NA))
  expect_identical(attr(x, "provenance")$rna_unit, "log2 RPKM")
  expect_false("rna" %in% names(suppressMessages(genProt("CD274", rna = FALSE))))
  p <- ggplot2::ggplot_build(plotProt(x))
  expect_equal(nrow(p$data[[1L]]), 2L)
  expect_equal(nrow(p$layout$layout), 4L)
  expect_silent(ggplot2::ggplot_build(plotProt(x[x$gene == "INS", ])))
  protein$patientId[1L] <- "P1"
  expect_error(genProt("CD274"), "do not match")
})

test_that("protein catalog and contrast filters use source tissues and study IDs", {
  atlas <- data.frame(gene = c("A", "A"), study = "5xFAD", comparison = "5xFAD vs wild type",
                      tissue = c("cortex", "hippocampus"), accession = "PXD030348",
                      effect = c(-0.2, 0.6), p_adjust = c(0.2, 0.01),
                      ensembl = "ENSMUSG00000000001", stage = "8 months")
  attr(atlas, "provenance") <- list(output = "contrast", source = "test", effect_unit = "coefficient")
  local_mocked_bindings(protContrastAtlas = function(org) atlas)
  catalog <- listBiosamples(source = "prot", org = "mouse", condition = "disease")
  expect_equal(nrow(catalog), 2L)
  x <- suppressMessages(genProt("A", org = "mouse", study = "5xFAD", tissue = "hippo", output = "contrast"))
  expect_identical(x$effect, 0.6)
  expect_identical(x$tissue, "hippocampus")
  expect_silent(ggplot2::ggplot_build(plotProt(x)))
})

test_that("normal tissue queries preserve protein groups and missing measurements", {
  atlas <- list(
    data = data.frame(gene = "Mbp", tissue = rep(c("Kidneys", "Liver"), 2),
                      protein = c(4, NA, 0, 5), protein_id = rep(c("P1", "P2"), each = 2)),
    tissues = c("Kidneys", "Liver"), id_column = "protein_id",
    provenance = list(study = "normal", source = "Mouse atlas", protein_unit = "log10 iBAQ")
  )
  local_mocked_bindings(protNormalAtlas = function(org) atlas)
  expect_identical(genProt(org = "mouse")$tissue, c("Kidneys", "Liver"))
  x <- suppressMessages(genProt(c("Mbp", "P1", "Unknown"), org = "mouse", tissue = "kidney"))
  expect_identical(x$protein, c(4, 0, NA_real_))
  expect_identical(x$protein_id, c("P1", "P2", NA_character_))
  expect_false("rna" %in% names(x))
  expect_error(genProt("Mbp", org = "mouse", rna = TRUE), "available for CPTAC")
  p <- ggplot2::ggplot_build(plotProt(x))
  expect_equal(nrow(p$data[[1L]]), 2L)
  expect_equal(nrow(p$data[[2L]]), 1L)
})
