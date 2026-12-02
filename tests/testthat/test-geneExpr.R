test_that("GTEx batches preserve row order, duplicates, and source values", {
  path <- tempfile(fileext = ".gct.gz")
  on.exit(unlink(path))
  gz <- gzfile(path, "wt")
  writeLines(c("#1.2", "2\t2", "Name\tDescription\tLiver\tBrain - Cortex",
               "ENSG00000000001.2\tA\t0\t3.5",
               "ENSG00000000002.4\tB\t5.25\t1"), gz)
  close(gz)
  testthat::local_mocked_bindings(exprArchive = function(atlas) path)
  x <- geneExpr(c("b", "ENSG00000000001.6", "unknown", NA, "B"))
  expect_identical(x$status$status, c("available", "available", "not_found", "missing_input", "available"))
  expect_identical(x$data$input_row, c(1L, 1L, 2L, 2L, 5L, 5L))
  expect_equal(x$data$expression, c(5.25, 1, 0, 3.5, 5.25, 1))
  expect_true(all(is.na(x$data$q25)))
  expect_equal(x$sources$release, "GTEx v8")
})

test_that("TCGA batches summarize samples within their reported types", {
  sample_ids <- c("A", "B", "C")
  testthat::local_mocked_bindings(
    contextJson = function(...) data.frame(sampleId = sample_ids,
                                          sampleType = c("Tumor", "Tumor", "Normal")),
    exprPortalPost = function(path, payload, query = NULL) {
      if (path == "genes/fetch") {
        return(data.frame(entrezGeneId = 7157L, hugoGeneSymbol = "TP53"))
      }
      expect_equal(as.integer(payload$entrezGeneIds), 7157L)
      data.frame(sampleId = sample_ids, patientId = c("D1", "D1", "D2"),
                 entrezGeneId = 7157L, value = c(2, 6, 1))
    }
  )
  x <- geneExpr(c("7157", "TP53"), atlas = "tcga")
  tumor <- subset(x$data, group == "Tumor")
  expect_equal(tumor$expression, c(4, 4))
  expect_equal(tumor$q25, c(3, 3))
  expect_identical(tumor$n, c(2L, 2L))
  expect_identical(tumor$donors, c(1L, 1L))
  expect_error(geneExpr("TP53", atlas = "tcga", study = "../other"), "PanCancer Atlas")
})
