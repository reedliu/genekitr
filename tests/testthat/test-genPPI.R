test_that("PPI integrates directionless records without double-counting studies", {
  make <- function(a, b, source, record, pmid, evidence) {
    data.frame(gene_a = a, gene_b = b, protein_a = "P12345", protein_b = "Q12345",
      source = source, imported_from = source, evidence = evidence, method = "test",
      pmid = pmid, record_id = record, host = NA_character_, expansion = NA_character_,
      mutant = NA_character_)
  }
  local_mocked_bindings(
    ppiResolve = function(ids, org) data.frame(input = ids, gene = ids, status = "resolved"),
    ppiIntAct = function(gene, org) make("PDCD1", "CD274", "IntAct", "EBI-1", "123", "Direct interaction"),
    ppiBioGRID = function(org) make("CD274", "PDCD1", "BioGRID", "1", "123", "Physical association")
  )
  x <- genPPI("CD274", "PDCD1")
  expect_equal(x$studies, 1L)
  expect_equal(x$records, 2L)
  expect_identical(x$evidence, "Direct interaction")
  expect_equal(nrow(genPPI("CD274", "PDCD1", output = "full")), 2L)
  expect_true(all(attr(genPPI("CD274", "USP22"), "queries")$status == "no_record"))
  expect_s3_class(plotPPI(x), "ggplot")
  expect_equal(ggplot2::ggplot_build(plotPPI(x))$plot$data$studies, 1)
})

test_that("IntAct classifies expansions as physical and rejects negative or mixed species", {
  entry <- list(taxIdA = 9606L, taxIdB = 9606L, typeMIA = "MI:0326", typeMIB = "MI:0326",
    negative = FALSE, typeMIIdentifier = "MI:0407", expansionMethod = "spoke expansion",
    moleculeA = "CD274", moleculeB = "PDCD1", idA = "Q9NZQ7 (uniprotkb)",
    idB = "Q15116 (uniprotkb)", ac = "EBI-1", publicationPubmedIdentifier = "123")
  x <- ppiIntActRecords(list(entry,
    utils::modifyList(entry, list(negative = TRUE)),
    utils::modifyList(entry, list(taxIdB = 10090L))), "CD274", "human")
  expect_equal(nrow(x), 1L)
  expect_identical(x$evidence, "Physical association")
  expect_identical(x$protein_b, "Q15116")
})

test_that("a failed source remains distinguishable from a successful empty search", {
  local_mocked_bindings(
    ppiResolve = function(ids, org) data.frame(input = ids, gene = ids, status = "resolved"),
    ppiIntAct = function(gene, org) stop("offline"),
    ppiBioGRID = function(org) ppiEmpty()
  )
  expect_warning(x <- genPPI("CD274"), "PPI data unavailable")
  expect_equal(nrow(x), 0L)
  expect_identical(attr(x, "queries")$status, c("source_unavailable", "no_record"))
})
