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
  peaks <- subset(x$top, rank == 1L)
  expect_identical(peaks$group, c("Liver", "Brain - Cortex", "Liver"))
  expect_identical(peaks$groups_measured, rep(2L, 3L))
  expect_identical(peaks$groups_at_half_peak, rep(1L, 3L))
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
  x <- geneExpr(c("7157", "TP53"), atlas = "tcga",
                study = "brca_tcga_pan_can_atlas_2018")
  tumor <- subset(x$data, group == "Tumor")
  expect_equal(tumor$expression, c(4, 4))
  expect_equal(tumor$q25, c(3, 3))
  expect_identical(tumor$n, c(2L, 2L))
  expect_identical(tumor$donors, c(1L, 1L))
  expect_error(geneExpr("TP53", atlas = "tcga", study = "../other"), "PanCancer Atlas")
})

test_that("TCGA defaults to Xena and filters by cancer without pooling sample types", {
  samples <- data.frame(sample_id = c("A", "B", "C"), cancer = c("BRCA", "BRCA", "LUAD"),
                        sample_type = c("Primary Tumor", "Solid Tissue Normal", "Primary Tumor"),
                        donor = c("D1", "D1", "D2"))
  requested <- NULL
  testthat::local_mocked_bindings(
    exprXenaSamples = function() samples,
    exprXenaFetch = function(dataset, samples, fields) {
      requested <<- samples
      expect_identical(dataset, exprXenaDataset)
      lapply(fields, function(field) {
        if (field == "UNKNOWN") rep("NaN", length(samples)) else c(A = 8, B = 4, C = 12)[samples]
      })
    }
  )
  x <- geneExpr(c("TP53", "UNKNOWN"), atlas = "tcga")
  expect_identical(requested, samples$sample_id)
  expect_identical(x$status$status, c("available", "not_found"))
  expect_identical(x$data$group, c("BRCA", "BRCA", "LUAD"))
  expect_identical(x$data$sample_type, samples$sample_type)
  expect_equal(x$data$expression, c(8, 4, 12))
  expect_identical(x$sources$unit, exprXenaUnit)
  y <- geneExpr("TP53", atlas = "tcga", study = "luad")
  expect_identical(requested, "C")
  expect_identical(y$data$group, "LUAD")
  expect_equal(y$data$expression, 12)
  expect_identical(x$contrast$status, c("few_donors", "no_normal"))
  expect_identical(x$contrast$paired_status, c("few_pairs", "no_pairs"))
  expect_equal(x$contrast$paired_delta, c(4, NA_real_))
  expect_identical(x$contrast$opposite_direction, c(FALSE, NA))
})

test_that("TCGA contrast weights donors equally and excludes other sample types", {
  sample_types <- c(rep("Primary Tumor", 4), rep("Solid Tissue Normal", 3), "Metastatic")
  samples <- data.frame(cancer = "BRCA", sample_type = sample_types,
                        donor = c("A", "A", "A", "B", "A", "A", "C", "A"),
                        sample_id = letters[seq_along(sample_types)])
  testthat::local_mocked_bindings(
    exprXenaSamples = function() samples,
    exprXenaFetch = function(...) list(c(10, 14, 16, 6, 2, 4, 3, 200))
  )
  x <- geneExpr("TP53", atlas = "tcga")
  expect_equal(x$contrast$tumor_median, 10)
  expect_equal(x$contrast$normal_median, 3)
  expect_equal(x$contrast$delta, 7)
  expect_identical(x$contrast$tumor_donors, 2L)
  expect_identical(x$contrast$normal_donors, 2L)
  expect_identical(x$contrast$paired_donors, 1L)
  expect_equal(x$contrast$paired_delta, 11)
  discordant <- exprXenaContrast(c(2, 2, 2, 20, 6, 6, 6, 200), samples, 1L,
                               "TP53", "TP53", x$data)
  expect_true(discordant$opposite_direction)
})

test_that("single-cell expression supports versioned IDs, ties and zero profiles", {
  testthat::skip_if(Sys.which("zip") == "", "The fixture requires the zip utility.")
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  archive <- file.path(directory, "fixture.zip")
  tsv <- file.path(directory, "rna_single_cell_type.tsv")
  lines <- c("Gene\tGene name\tCell type\tnCPM",
             "ENSG00000000001\tA\tt-cells\t8",
             "ENSG00000000001\tA\tb-cells\t8",
             "ENSG00000000001\tA\tmonocytes\t4",
             "ENSG00000000001\tA\tneutrophils\t1",
             "ENSG00000000002\tB\tt-cells\t0",
             "ENSG00000000002\tB\tb-cells\t0")
  writeLines(lines, tsv)
  utils::zip(archive, tsv, flags = "-jq")
  testthat::local_mocked_bindings(exprArchive = function(atlas) archive)
  x <- geneExpr("ENSG00000000001.1, B\nunknown", atlas = "cell")
  expect_identical(x$status$status, c("available", "available", "not_found"))
  expect_identical(x$top$rank, c(1L, 1L, 3L, NA_integer_))
  expect_identical(x$top$groups_at_half_peak, c(3L, 3L, 3L, 0L))
  expect_identical(x$top$group, c("b-cells", "t-cells", "monocytes", NA_character_))
  expect_true(all(x$data$unit == "nCPM"))
  expect_output(print(x), "no positive values", fixed = TRUE)
})
