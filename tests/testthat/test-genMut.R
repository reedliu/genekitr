test_that("genMut uses profiling flags and joins expression by sample", {
  study <- "skcm_tcga_pan_can_atlas_2018"
  gistic <- paste0(study, "_gistic")
  cna <- data.frame(sampleId = c("S4", "S2", "S1"), patientId = c("P3", "P1", "P1"),
                    entrezGeneId = 29126L, value = c(1, -2, 0))
  samples <- data.frame(sampleId = c("S1", "S2", "S3", "S4"),
                        patientId = c("P1", "P1", "P2", "P3"), sampleType = "Metastatic")
  panel <- data.frame(sampleId = c("S4", "S3", "S1", "S2"), profiled = c(FALSE, TRUE, TRUE, TRUE))
  local_mocked_bindings(
    contextJson = function(url, query) {
      if (endsWith(url, "/samples")) return(samples)
      if (endsWith(url, gistic)) {
        return(list(studyId = study, molecularProfileId = gistic,
                    molecularAlterationType = "COPY_NUMBER_ALTERATION", datatype = "DISCRETE"))
      }
      list(studyId = study, molecularAlterationType = "MUTATION_EXTENDED",
           description = "Mutation data from whole exome sequencing.")
    },
    exprPortalPost = function(path, payload, query = NULL) {
      if (path == "genes/fetch") {
        ids <- c(JAK1 = 3716L, CD274 = 29126L, JAK2 = 3717L)
        return(data.frame(entrezGeneId = unname(ids[payload]), hugoGeneSymbol = as.character(payload)))
      }
      if (endsWith(path, "gene-panel-data/fetch")) return(panel)
      if (endsWith(path, "mutations/fetch")) {
        if (!3716L %in% payload$entrezGeneIds) return(list())
        return(data.frame(sampleId = "S2", entrezGeneId = 3716L, proteinChange = c("E1*", "A2V"),
                          mutationType = c("Nonsense_Mutation", "Missense_Mutation"),
                          ncbiBuild = "GRCh37"))
      }
      if (grepl(gistic, path, fixed = TRUE)) {
        expect_identical(payload$sampleListId, paste0(study, "_cna"))
        return(cna)
      }
      data.frame(sampleId = c("S4", "S2", "S1"), patientId = c("P3", "P1", "P1"),
                 entrezGeneId = 29126L, value = c(7, 2, 1))
    }
  )
  summary <- genMut(c("jak1", "JAK2"))
  expect_equal(summary$mutated_samples, c(1, 0))
  expect_equal(summary$profiled_samples, c(3, 3))
  expect_equal(summary$fraction, c(1 / 3, 0))
  expect_identical(genMut("JAK1", output = "full")$protein, c("E1*", "A2V"))
  expect_equal(nrow(genMut("JAK2", output = "full")), 0L)
  rows <- genMut("JAK1", expr = "CD274")
  expect_identical(rows$status, c("no_mutation_reported", "mutation_reported", "no_mutation_reported", "not_profiled"))
  expect_identical(rows$expression_CD274, c(1, 2, NA_real_, 7))
  expect_identical(rows$patient, samples$patientId)
  classified <- genMut("JAK1", expr = "CD274", classify = TRUE)
  expect_identical(classified$consequence,
                   c("no_mutation_reported", "stop_splice", "no_mutation_reported", NA_character_))
  expect_true(all(is.na(genMut("JAK2", classify = TRUE)$consequence[!panel$profiled[match(
    samples$sampleId, panel$sampleId
  )]])))
  joined <- genMut("JAK1", expr = "CD274", cna = "CD274")
  expect_identical(joined$cna_CD274, c(0, -2, NA_real_, 1))
  expect_identical(joined$expression_CD274, rows$expression_CD274)
  expect_identical(attr(joined, "provenance")$cna_profile, gistic)
  cna$value[1] <- 3
  expect_error(genMut("JAK1", cna = "CD274"), "invalid GISTIC")
  panel <- panel[-1L, ]
  expect_error(genMut("JAK1"), "incomplete mutation profiling information")
})

test_that("mutation contrasts use profiled patients and preserve copy-number eligibility", {
  d <- data.frame(gene = "JAK1", sample = LETTERS[1:9], patient = letters[1:9],
                  sample_type = c(rep("Primary Solid Tumor", 7), "Metastatic", NA),
                  status = c(rep("no_mutation_reported", 3), rep("mutation_reported", 3),
                             "not_profiled", "mutation_reported", "mutation_reported"),
                  consequence = c(rep("no_mutation_reported", 3), "missense_only", "stop_splice",
                                  "stop_splice", NA, "stop_splice", "stop_splice"),
                  expression_CD274 = c(1, 3, 7, 3, 7, 15, 31, 15, 7),
                  cna_CD274 = c(0, 0, 0, -1, 0, 1, 2, 2, NA))
  fit <- genMutEffect(d, boot = 100)
  expect_identical(fit$n, c(1L, 3L, 1L, 2L))
  expect_equal(fit$difference, c(NA, 0, 0, 1.5))
  expect_true(all(is.na(fit$lower)))
  expect_equal(attr(fit, "influence")$leave_one_out_min, 1)
  expect_equal(attr(fit, "influence")$leave_one_out_max, 2)
  expect_equal(sum(attr(fit, "audit")$excluded), 2)
  expect_equal(nrow(ggplot2::ggplot_build(plotMut(fit))$data[[1]]), 7)
  copy <- genMutEffect(d, group = "cna_CD274", boot = 100)
  expect_true("G" %in% attr(copy, "data")$sample)
  d$patient[2] <- d$patient[1]
  expect_error(genMutEffect(d), "unique.*patient")
})

test_that("HM450 measurements use the exact sample and patient", {
  study <- "skcm_tcga_pan_can_atlas_2018"
  profile <- paste0(study, "_methylation_hm450")
  samples <- data.frame(sampleId = c("S1", "S2", "S3"), patientId = c("P1", "P1", "P2"),
                        sampleType = c("Primary Solid Tumor", "Metastatic", "Metastatic"))
  meth <- data.frame(sampleId = c("S3", "S1"), patientId = c("P2", "P1"),
                     studyId = study, molecularProfileId = profile,
                     genericAssayStableId = "cg02823866", patientLevel = FALSE,
                     value = c("0.35", "0.80"))
  local_mocked_bindings(
    contextJson = function(url, query) {
      if (endsWith(url, "/samples")) return(samples)
      if (endsWith(url, "/generic-assay/cg02823866")) return(meth)
      if (endsWith(url, "/generic-assay/cg00000000")) return(list())
      if (endsWith(url, profile)) {
        return(list(studyId = study, molecularProfileId = profile,
                    genericAssayType = "METHYLATION", patientLevel = FALSE))
      }
      list(studyId = study, molecularAlterationType = "MUTATION_EXTENDED",
           description = "Mutation data from whole exome sequencing.")
    },
    exprPortalPost = function(path, payload, query = NULL) {
      if (path == "genes/fetch") {
        return(data.frame(entrezGeneId = 3716L, hugoGeneSymbol = as.character(payload)))
      }
      if (endsWith(path, "gene-panel-data/fetch")) {
        return(data.frame(sampleId = samples$sampleId, profiled = TRUE))
      }
      if (endsWith(path, "mutations/fetch")) return(list())
      data.frame(sampleId = "S2", patientId = "P1", entrezGeneId = 3716L, value = 18)
    }
  )
  result <- genMut("JAK1", expr = "CD274", meth = " CG02823866 ")
  expect_identical(result$methylation_cg02823866, c(0.8, NA_real_, 0.35))
  expect_identical(result$expression_CD274, c(NA_real_, 18, NA_real_))
  expect_identical(attr(result, "provenance")$methylation_profile, profile)
  expect_message(empty <- genMut("JAK1", meth = "cg00000000"), "No HM450 measurements")
  expect_true(all(is.na(empty$methylation_cg00000000)))
  expect_error(genMut("JAK1", meth = "CD274"), "HM450 probe IDs")
  expect_error(genMut("JAK1", output = "full", meth = "cg02823866"), "add DNA methylation")
  meth$patientId[1] <- "P1"
  expect_error(genMut("JAK1", meth = "cg02823866"), "do not match")
})

test_that("probe discovery filters exact symbols and counts same-sample RNA coverage", {
  study <- "skcm_tcga_pan_can_atlas_2018"
  profile <- paste0(study, "_methylation_hm450")
  rna_profile <- paste0(study, "_rna_seq_v2_mrna")
  samples <- data.frame(sampleId = c("A", "B", "C"), patientId = c("P1", "P1", "P2"),
                        sampleType = c("Primary", "Metastatic", "Metastatic"))
  beta <- data.frame(sampleId = c("C", "A"), patientId = c("P2", "P1"),
                     studyId = study, molecularProfileId = profile, patientLevel = FALSE,
                     genericAssayStableId = "cg02823866", value = c("0", "0.4"))
  local_mocked_bindings(
    contextJson = function(url, query) {
      if (endsWith(url, "/samples")) return(samples)
      stopifnot(endsWith(url, profile))
      list(studyId = study, molecularProfileId = profile,
           genericAssayType = "METHYLATION", patientLevel = FALSE)
    },
    exprPortalPost = function(path, payload, query = NULL) {
      if (path == "genes/fetch") {
        return(data.frame(entrezGeneId = 29126L, hugoGeneSymbol = as.character(payload)))
      }
      if (path == "generic-assay-meta/fetch") {
        expect_identical(unname(query["pageNumber"]), "0")
        rows <- data.frame(stableId = c("cg02823866", "cg00000001"))
        rows$genericEntityMetaProperties <- data.frame(NAME = c("CD274", "CD274-AS1"),
          TRANSCRIPT_ID = c("NM_014143", NA), DESCRIPTION = c("TSS200", NA))
        return(rows)
      }
      if (startsWith(path, "generic_assay_data/")) {
        expect_identical(as.character(payload$genericAssayStableIds), "cg02823866")
        return(beta)
      }
      stopifnot(endsWith(path, "molecular-data/fetch"))
      data.frame(sampleId = c("A", "B"), patientId = "P1", entrezGeneId = 29126L,
                 molecularProfileId = rna_profile, value = c(0, 2))
    }
  )
  coverage <- genMut("cd274", output = "probes")
  expect_identical(coverage$probe, rep("cg02823866", 2L))
  expect_identical(coverage$region, rep("TSS200", 2L))
  expect_identical(coverage$total, c(2L, 1L))
  expect_identical(coverage$methylation_n, c(1L, 1L))
  expect_identical(coverage$paired_n, c(0L, 1L))
  expect_equal(nrow(genMut("TP53", output = "probes")), 0L)
  beta$patientId[1L] <- "P1"
  expect_error(genMut("CD274", output = "probes"), "do not match")
})

test_that("probes annotated to several genes are kept for each of them", {
  local_mocked_bindings(exprPortalPost = function(path, payload, query = NULL) {
    rows <- data.frame(stableId = c("cg16867657", "cg25151806", "cg23856967", "cg00000001"))
    rows$genericEntityMetaProperties <- data.frame(NAME = c("ELOVL2;ELOVL2-AS1", "ELOVL2", "ELOVL2-AS1", NA),
                                                   DESCRIPTION = c(NA, "TSS1500", NA, NA))
    rows
  })
  catalog <- mutProbeCatalog("ELOVL2", "paad_tcga_pan_can_atlas_2018_methylation_hm450")
  expect_setequal(catalog$probe, c("cg16867657", "cg25151806"))
  expect_identical(mutProbeCatalog("ELOVL2-AS1", "x")$probe, c("cg16867657", "cg23856967"))
})
