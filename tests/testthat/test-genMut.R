test_that("genMut uses profiling flags and joins expression by sample", {
  samples <- data.frame(sampleId = c("S1", "S2", "S3", "S4"),
                        patientId = c("P1", "P1", "P2", "P3"), sampleType = "Metastatic")
  panel <- data.frame(sampleId = c("S4", "S3", "S1", "S2"), profiled = c(FALSE, TRUE, TRUE, TRUE))
  local_mocked_bindings(
    contextJson = function(url, query) {
      if (endsWith(url, "/samples")) return(samples)
      list(studyId = "skcm_tcga_pan_can_atlas_2018", molecularAlterationType = "MUTATION_EXTENDED",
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
                          ncbiBuild = "GRCh37"))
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
  panel <- panel[-1L, ]
  expect_error(genMut("JAK1"), "incomplete mutation profiling information")
})
