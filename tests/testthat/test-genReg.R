test_that("genReg joins study metadata and distinguishes absent tests from zero responses", {
  reference <- list(
    provenance = list(schema = 1L, preview = FALSE),
    edges = data.frame(gene = "A", regulator = c("ACT", "REP", "MIX", "NONE"),
                       collectri = c("activation", "repression", "mixed", "activation")),
    experiments = data.frame(dataset = paste0("D", 1:8),
      regulator = c("ACT", "ACT", "ACT", "REP", "MIX", "ACT", "UNLISTED", "REP"),
      regulator_ensembl = "ENSG00000000001",
      cell = c(rep("HCT 116", 5), "HeLa", "HCT 116", "HCT 116"),
      tissue = "Large_Intestine", method = rep("shRNA", 8),
      perturbation = c("Knock_down", "Knock_out", "mutation", rep("Knock_down", 5)),
      n_samples = 4L, n_control = 2L, n_treated = 2L, accession = "GSE123",
      accession_url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE123",
      status = "modeled"),
    effects = data.frame(gene = "A", dataset = paste0("D", 1:8),
      log2fc = c(-2, 3, -1, 2, -1, -7, -2, -2), padj = c(rep(0.01, 7), 0.4))
  )
  withr::local_options(genekitr.reg_reference = NULL, genekitr.reg_endpoint = NULL)
  local_mocked_bindings(regOnlineReference = function(endpoint, genes, cell, direction, source, species) {
    expect_identical(endpoint, "https://genekitgulation-lhqgnjsyas.cn-shenzhen.fcapp.run")
    expect_identical(source, "gpsadb")
    reference
  })
  simple <- genReg(" a ", cell = "hct116")
  expect_equal(unlist(subset(simple, regulator == "ACT")[c("tested", "supporting", "opposing", "other")],
                      use.names = FALSE),
               c(3L, 1L, 1L, 1L))
  expect_identical(subset(simple, regulator == "REP")$tested, 2L)
  expect_identical(subset(simple, regulator == "REP")$opposing, 0L)
  expect_identical(subset(simple, regulator == "MIX")$other, 1L)
  expect_identical(subset(simple, regulator == "NONE")$tested, 0L)
  expect_identical(subset(simple, regulator == "NONE")$supporting, NA_integer_)
  full <- genReg("A", cell = "hct116", output = "full")
  expect_equal(nrow(full), 5L)
  expect_true(all(vapply(full$metadata, function(study) {
    identical(study$cell, "HCT 116") && identical(study$n_treated, 2L)
  }, logical(1L))))
  expect_identical(full$metadata[[1L]]$accession, "GSE123")
  expect_identical(attr(simple, "provenance")$query_source, "GPSAdb")
  expect_false(any(c("accession", "accession_url", "study_title", "regulator_ensembl", "cell") %in% names(full)))
  expect_identical(full$evidence[match(c("D1", "D2", "D3"), full$dataset)],
                   c("supporting", "opposing", "not_comparable"))
  expect_error(genReg("ENSG00000141510"), "human gene symbols")
})

test_that("the bundled Genekitr preview resolves D26005 offline", {
  path <- system.file("extdata", "regulation", "reference.rds", package = "genekitr")
  withr::local_options(genekitr.reg_reference = path)
  expect_message(x <- genReg("CDKN1A", cell = "iPSCs", output = "full"), "5 modeled GPSAdb datasets")
  row <- subset(x, dataset == "D26005")
  expect_identical(row$regulator, "CREBBP")
  expect_identical(row$metadata[[1L]]$accession, "GSE250567")
  expect_identical(as.integer(c(row$n_control, row$metadata[[1L]]$n_control,
                                row$n_treated, row$metadata[[1L]]$n_treated)), c(5L, 6L))
  expect_equal(row$log2fc, -1.7425, tolerance = 1e-4)
})

test_that("genReg finds downstream responses without curated edges", {
  path <- system.file("extdata", "regulation", "reference.rds", package = "genekitr")
  withr::local_options(genekitr.reg_reference = path)
  down <- suppressMessages(genReg("CDKN1A", direction = "downstream", output = "full"))
  expect_setequal(down$dataset, c("D22430", "D25875"))
  expect_true(all(down$regulator == "CDKN1A" & down$gene != "CDKN1A"))
  expect_false("collectri" %in% names(down))
  expect_true(all(down$evidence == "no_reference"))
  filtered <- suppressMessages(genReg("CDKN1A", cell = "IMR-90", direction = "downstream"))
  expect_true(nrow(filtered) > 0L && all(filtered$changed == 1L))
  expect_setequal(filtered$gene, down$gene[down$cell == "IMR-90"])
  both <- suppressMessages(genReg("CDKN1A", direction = "both"))
  expect_setequal(both$direction, c("upstream", "downstream"))
  expect_true(all(both$query == "CDKN1A"))
})
