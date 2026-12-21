test_that("plotColoc verifies phenotype and uses recorded placements for GRCh37", {
  coloc <- data.frame(gene = "FADS1", tissue = "Liver", qtl = "eqtl", phenotype = "Cholelithiasis",
                      gwas_study = "FINNGEN_R12_K11_CHOLELITH", h4 = 0.944, shared_variants = 20L,
                      query_variant = "11_61802358_C_T")
  phewas <- data.frame(assembly = "GRCh37", variant = "11:61569830:C:T",
                       trait = " Cholelithiasis ", phenotype_id = "574.1", rsid = "rs174546",
                       status = "reported", effect_allele = "T", effect_scale = "log odds",
                       cohort = "UK Biobank SAIGE", beta = 0.08, se = 0.01, cases = 13777)
  placements <- data.frame(rsid = "rs174546", assembly = c("GRCh37", "GRCh38"),
                           key = c("11:61569830:C:T", "11:61802358:C:T"))
  attr(phewas, "provenance") <- list(dbsnp_placements = placements)
  local_mocked_bindings(phewasRefSnp = function(...) stop("unexpected request"))
  expect_s3_class(plotColoc(coloc, phewas = phewas), "patchwork")
  different <- phewas
  different$trait <- "Benign neoplasm: Colon"
  different$phenotype_id <- "CD2_BENIGN_COLON"
  expect_error(plotColoc(coloc, phewas = different), "phenotype does not match")
  misspelled_label <- phewas
  misspelled_label$trait <- "Gallstone disease"
  map <- data.frame(cohort = phewas$cohort, phenotype_id = phewas$phenotype_id,
                    gwas_study = coloc$gwas_study)
  expect_s3_class(plotColoc(coloc, phewas = misspelled_label, phenotype_map = map), "patchwork")
  phewas$variant <- "11:61569831:C:T"
  local_mocked_bindings(phewasRefSnp = function(id) list(rsid = id, variants = placements[c("assembly", "key")]))
  expect_error(plotColoc(coloc, phewas = phewas), "does not match the dbSNP")
})
