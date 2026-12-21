test_that("a custom collection preserves member provenance and unconverted members", {
  reference <- tempfile()
  on.exit(unlink(reference))
  writeLines(c("organism\tkey\tentrezid\tkind\tsource\trecord",
               "hsapiens\tTP53\t7157\tsymbol\tHGNC\t11998",
               "hsapiens\t7157\t7157\tentrezid\tNCBI\t7157"), reference)
  sets <- list(geneset = data.frame(term = c("set1", "set1", "set2", "set2"),
                                    gene = c("TP53", "absent", "TP53", "TP53")),
               geneset_name = data.frame(term = c("set1", "set2"), label = c("First", "Second")),
               organism = "hsapiens")
  attr(sets, "annotation") <- list(version = "2026-12-01")
  input <- c("set2", "set1", "missing", "set2")
  output <- suppressMessages(transId(input, geneset = sets, entrez_reference = reference, keepNA = TRUE))
  expect_equal(output$input_id, input[c(1, 2, 2, 3, 4)])
  expect_equal(output$term_name, c("Second", "First", "First", NA, "Second"))
  expect_equal(output$gene_id, c("TP53", "TP53", "absent", NA, "TP53"))
  expect_equal(output$entrezid, c("7157", "7157", NA, NA, "7157"))
  expect_equal(attr(output, "mapping_audit")$auto$status$input_id, c("TP53", "absent"))
  expect_equal(attr(output, "geneset_annotation")$collection$version, "2026-12-01")
  expect_error(transId("set1", org = "mouse", geneset = sets), "does not match")
  expect_error(transId("mmu04110", org = "human"), "prefix does not match")
})

test_that("gene symbols that resemble KEGG terms stay in gene conversion", {
  ids <- c("MGC70870", "LOC93463", "MGC34796")
  local_mocked_bindings(convertGeneIds = function(id, ...) {
    data.frame(input_id = id, entrezid = seq_along(id))
  })
  for (id in ids) expect_identical(transId(id, org = "human")$input_id, id)
  expect_identical(transId(ids, org = "human")$input_id, ids)
  terms <- transIdTerms(c(ids, "hsa04110", "path:HSA04110", "GO:0006915"), NULL)
  expect_identical(terms$source, c(rep("gene", 3), "KEGG", "KEGG", "GO"))
  expect_identical(terms$token[4:5], rep("hsa04110", 2))
})

test_that("RefSeq summaries follow the Entrez gene selected for each output row", {
  reference <- tempfile()
  on.exit(unlink(reference))
  writeLines(c("organism\tkey\tentrezid\tkind\tsource\trecord",
               "hsapiens\tOLD\t10\talias\tHGNC\t1",
               "hsapiens\tOLD\t20\talias\tHGNC\t2",
               "hsapiens\tP04637\t10\tuniprot\tUniProtKB\ttest",
               "hsapiens\tQ06643\t20\tuniprot\tUniProtKB\ttest",
               "hsapiens\tP12345\t10\tuniprot\tUniProtKB\ttest",
               "hsapiens\tP12345\t20\tuniprot\tUniProtKB\ttest"), reference)
  text <- "Gene ten. [provided by RefSeq, Jul 2024]"
  testthat::local_mocked_bindings(
    legacySummaryTable = function(...) data.frame(entrezid = c("10", "20"),
      summary = c(text, "Gene twenty. [provided by Alliance of Genome Resources, Jul 2024]"))
  )
  ids <- c("OLD", "missing")
  normal <- suppressMessages(transId(ids, "uniprot", entrez_reference = reference, keepNA = TRUE))
  annotated <- suppressMessages(transId(ids, "uniprot", entrez_reference = reference,
                                        keepNA = TRUE, addinfo = TRUE))
  expect_identical(annotated$uniprot, normal$uniprot)
  expect_identical(attr(annotated, "mapping_audit"), attr(normal, "mapping_audit"))
  expect_equal(annotated$summary[annotated$uniprot %in% "P04637"], text)
  expect_true(all(is.na(annotated$summary[!annotated$uniprot %in% "P04637"])))
})
