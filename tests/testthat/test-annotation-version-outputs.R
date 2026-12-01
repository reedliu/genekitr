test_that("annotation comparison reports changed members and matched testing families", {
  reference <- data.frame(term = c("T1", "T1", "T2", "T2"), gene = c("A", "B", "D", "E"))
  comparison <- data.frame(term = c("T1", "T1", "T3", "T3", "T4"),
                           gene = c("A", "C", "B", "C", "A"))
  result <- compareAnnotationVersions(c("A", "C", "C"), LETTERS[1:6], reference,
                                       comparison, min_gset_size = 2)
  expect_identical(result$terms$tested_in, c("both", "reference", "comparison", "neither"))
  expect_equal(result$summary$tested_both, 1)
  expect_equal(result$terms$p_value_reference[2], 1)
  expect_equal(result$terms$p_common_comparison[1], phyper(1, 2, 4, 2, lower.tail = FALSE))
  t1 <- subset(result$membership_changes, term_id == "T1")
  expect_equal(t1$gene_id, c("C", "B"))
  expect_equal(t1$foreground, c(TRUE, FALSE))
  expect_error(compareAnnotationVersions("Z", LETTERS[1:6], reference, comparison), "universe")
})

test_that("ratios accept numbers and fractions with useful missing values", {
  df <- data.frame(Description = rep("Term", 4), Count = 1, FoldEnrich = 2,
                   GeneRatio = c("1 / 4", "5e-1", "0/3", NA_character_))
  expect_equal(as.enrichdat(df)$GeneRatio, c(0.25, 0.5, 0, NA_real_))
  df$GeneRatio[2] <- "2/0"
  expect_error(as.enrichdat(df), "row 2")
  expect_error(parseGeneRatio("0.3 plus 0.2"), "row 1")
})

test_that("Excel carries available provenance for ORA and GSEA", {
  skip_if_not_installed("openxlsx")
  dir <- tempfile()
  fit <- structure(data.frame(term = "T1"),
      enrichment_provenance = list(method = "ORA", annotation = list(version = "v1"),
                                   background = list(effective = c("A", "B"))))
  gsea <- structure(list(gsea_df = data.frame(term = "T2")),
      enrichment_provenance = list(method = "GSEA", annotation = list(version = "v2"),
                                   background = list(size = 3L)))
  expoSheet(list(fit, gsea), c("analysis_info", "ranked"), "result.xlsx", dir)
  path <- file.path(dir, "result.xlsx")
  expect_identical(openxlsx::getSheetNames(path), c("analysis_info", "ranked", "analysis_info_1"))
  info <- openxlsx::read.xlsx(path, sheet = "analysis_info_1")
  expect_identical(info$value[info$field == "annotation_version"], c("v1", "v2"))
  expect_identical(info$value[info$field == "background_size"], c("2", "3"))
  expect_identical(openxlsx::read.xlsx(path, sheet = "ranked")$term, "T2")
  expoSheet(list(data.frame(term = "T0")), "ordinary", "ordinary.xlsx", dir)
  expect_identical(openxlsx::getSheetNames(file.path(dir, "ordinary.xlsx")), "ordinary")
})
