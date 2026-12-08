test_that("pathway regulation counts each gene once and aligns the biosample", {
  de <- data.frame(gene_id = c("CDKN1A", "MDM2", "BBC3"), group = "RNA",
                   log2fc = c(1, -1, 2), p_adjust = c(.01, .01, .01))
  gs <- data.frame(term = "TP53", gene = de$gene_id)
  fit <- cellEnrich(de, gs, scope = "all_tested", min_gset_size = 1)
  a <- data.frame(gene = c("CDKN1A", "CDKN1A", "CDKN1A", "MDM2", "BBC3"),
                  regulator = "TP53", log2fc = c(1, -2, -1, 1, 0), padj = .01,
                  dataset = "D1", cell = "HCT 116")
  a$metadata <- rep(list(list(source = "GPSAdb", accession = "GSE1", method = "siRNA")), nrow(a))
  attr(a, "provenance") <- list(direction = "downstream", species = "human")
  b <- data.frame(regulator = "TP53", target = c("CDKN1A", "MDM2"), cell = c("HCT_116", "A549"),
                  accession = c("SRX1", "SRX2"), score = c(4, 3))
  attr(b, "provenance") <- list(assembly = "hg38")
  x <- pathwayReg(fit, "TP53", "TP53", "HCT 116", regulation = a, binding = b)
  expect_equal(x$summary$same, 0)
  expect_equal(x$summary$opposite, 1)
  expect_equal(x$summary$mixed, 1)
  expect_equal(x$summary$unavailable, 1)
  expect_equal(x$summary$genes, 3)
  expect_equal(x$summary$input_genes, 3)
  expect_equal(x$perturbation$binding_peak, c(TRUE, TRUE, TRUE, NA, NA))
  expect_equal(nrow(x$binding), 1)
  expect_s3_class(plotPathwayReg(x), "ggplot")
  expect_error(pathwayReg(fit, "TP53", "MYC", regulation = a, binding = b),
               "requested regulator")
})
