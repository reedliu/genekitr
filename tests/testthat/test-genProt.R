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
