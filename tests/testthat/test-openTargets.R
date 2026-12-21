test_that("genColoc retains method, credible-set identity, and absence", {
  calls <- character()
  local_mocked_bindings(otClient = function() function(query = NULL) {
    if (is.null(query)) return(list(release = "26.12"))
    calls <<- c(calls, query)
    if (startsWith(query, "variant")) {
      set <- list(credibleSetId = "gwas-set", studyId = "GCST1",
                  traitFromSource = "test trait", leadVariantId = "11_61804006_T_C")
      rows <- if (grepl("GCST1", query, fixed = TRUE)) list(set) else list()
      return(list(variant = list(variantId = "11_61802358_C_T",
                                 credibleSetsView = list(count = length(rows), rows = rows))))
    }
    pair <- list(otherCredibleSetId = "qtl-set", targetApprovedSymbol = "FADS1",
                 biosampleName = "right lobe of liver", studyType = "eqtl",
                 colocalisationMethod = "COLOC_PIP", h3 = 0.1, h4 = 0.9, clpp = 0,
                 numberColocalisingVariants = 2L)
    list(credibleSet = list(credibleSetId = "gwas-set",
                            colocalisationView = list(count = 1L, rows = list(pair))))
  })
  x <- genColoc("chr11:61802358:C:T", "GCST1", "liver", output = "full")
  expect_identical(x$gwas_set, "gwas-set")
  expect_identical(x$qtl_set, "qtl-set")
  expect_equal(x$h4, 0.9)
  expect_true(is.na(x$clpp))
  expect_match(calls[2], "BIOSAMPLE_NAME")
  expect_identical(attr(x, "queries")$pairs, 1L)
  y <- genColoc("11:61802358:C:T", "GCST2")
  expect_equal(nrow(y), 0)
  expect_identical(attr(y, "queries")$status, "no_matching_gwas_set")
})

test_that("Open Targets pagination stops on incomplete or changing pages", {
  ok <- otPages(function(page, size) {
    ids <- seq_len(if (page == 0L) size else 1L) + page * size
    list(count = 101L, rows = as.list(ids))
  })
  expect_identical(unlist(ok$rows), seq_len(101L))
  expect_error(otPages(function(...) list(count = 100L, rows = list())), "incomplete page")
})

test_that("genDrug attaches stages and trial outcomes to the matching disease", {
  id <- "ENSG00000181634"
  report <- function(nct, disease, stage, flags = NULL, refs = NULL, type = "INDICATION") {
    list(id = nct, source = "ClinicalTrials.gov", clinicalStage = stage,
         qualityControls = flags, trialLiterature = refs, evidenceType = type,
         diseases = list(list(disease = disease)))
  }
  uc <- list(id = "MONDO_0005101", name = "ulcerative colitis")
  cd <- list(id = "MONDO_0005011", name = "Crohn's disease")
  publications <- list(list(id = "39321363", referenceType = "RESULT"),
                       list(id = "2468", referenceType = "BACKGROUND"))
  local_mocked_bindings(otClient = function() function(query = NULL) {
    if (is.null(query)) return(list(release = "26.12"))
    mechanism <- list(actionType = "INHIBITOR", curation = "electronic",
                      targets = list(list(id = id)))
    drug <- list(id = "CHEMBL5095370", name = "TULISOKIBART", maximumClinicalStage = "PHASE_3",
                 mechanismsOfAction = list(rows = list(mechanism)))
    rows <- list(report("nct04996797", uc, "PHASE_2", refs = publications),
                 report("nct00000002", cd, "PHASE_3"),
                 report("nct00000003", uc, "PHASE_4", flags = "PHASE_IV_NOT_APPROVED"),
                 report("nct00000004", uc, "WITHDRAWAL", type = "SAFETY"))
    list(target = list(id = id, approvedSymbol = "TNFSF15",
                       drugAndClinicalCandidates = list(count = 1L, rows = list(
                         list(drug = drug, clinicalReports = rows)))))
  })
  x <- genDrug(id, "Ulcerative Colitis", output = "full")
  a <- attr(x, "clinical_reports")
  expect_identical(x$disease_id, "MONDO_0005101")
  expect_identical(x$indication_stage, "PHASE_2")
  expect_identical(x$drug_stage, "PHASE_3")
  expect_identical(x$mechanism_source, "electronic")
  expect_identical(a$nct, c("NCT04996797", "NCT00000003"))
  expect_identical(a$result_pmid, c("39321363", NA_character_))
  expect_equal(nrow(genDrug(id, "non-existent disease")), 0L)
})
