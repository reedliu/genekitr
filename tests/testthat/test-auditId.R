reference_fixture <- function() {
  # Synthetic evidence for matching semantics, not an authoritative gene resource.
  data.frame(gene_id = c("A", "B", "A", "C"),
             symbol = c("GENEA", "GENEB", "GENEA", "GENEC"),
             alias = c("OLD_A; SHARED", "GENEA; SHARED", "OTHER_A", NA),
             entrezid = c("101", "102", "101", "103"),
             ensembl = c("ENSG000001.2", "ENSG000002", "ENSG000001", NA),
             stringsAsFactors = FALSE)
}

test_that("strict matching prioritizes exact identity and preserves lower evidence", {
  x <- auditId(c("GENEA", "SHARED", "OLD_A", "UNKNOWN"), reference_fixture())
  expect_identical(x$mapping$gene_id, c("A", NA_character_, "A", NA_character_))
  expect_identical(x$mapping$status, c("matched", "ambiguous", "matched", "unmatched"))
  expect_equal(x$mapping$candidate_count[1], 2L)
  h <- x$candidates[x$candidates$input_row_id == 1L, ]
  expect_true(all(h$candidate_gene_id[h$selected] == "A"))
  expect_true(any(h$candidate_gene_id == "B" & !h$selected))
  expect_true(all(!x$candidates$selected[x$candidates$input_row_id == 2L]))
  expect_equal(sum(x$summary$n_input), 4)
})

test_that("row identity, repeated inputs, missing inputs and collisions are distinct", {
  ids <- c("GENEA", "OLD_A", "GENEA", NA, "", "  ", "UNKNOWN")
  x <- auditId(ids, reference_fixture())
  expect_identical(x$mapping$input_id, ids)
  expect_identical(x$mapping$input_row_id, seq_along(ids))
  expect_identical(x$mapping$duplicated_input, c(TRUE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_identical(x$mapping$target_collision, c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_true(all(x$mapping$status[4:6] == "missing_input"))
  repeated <- auditId(c("GENEA", "GENEA"), reference_fixture())
  expect_false(any(repeated$mapping$target_collision))
})

test_that("mixed namespaces and versioned Ensembl IDs are matched per input", {
  ids <- c(" genea ", "102", "ENSG000001.99", "ENSG000002")
  x <- auditId(ids, reference_fixture(), source = "fixture", release = "test-1",
               organism = "synthetic", genome_build = "test-build")
  expect_identical(x$mapping$gene_id, c("A", "B", "A", "B"))
  expect_identical(x$mapping$input_id, ids)
  expect_equal(x$metadata$release, "test-1")
  expect_equal(x$metadata$genome_build, "test-build")
  numeric <- auditId(101, reference_fixture(), input_type = "entrezid")
  expect_identical(numeric$mapping$gene_id, "A")
})

test_that("all policy retains candidates without inventing unique assignments", {
  x <- auditId(c("GENEA", "OLD_A"), reference_fixture(), policy = "all")
  expect_identical(x$mapping$status, c("ambiguous", "matched"))
  expect_identical(x$mapping$gene_id, c(NA_character_, "A"))
  expect_true(all(x$candidates$selected))
})

test_that("multiple reference records do not create false gene ambiguity", {
  x <- auditId("101", reference_fixture())
  expect_equal(x$mapping$preferred_candidate_count, 1L)
  expect_equal(nrow(x$candidates), 2L)
  expect_equal(sort(x$candidates$reference_row_id), c(1L, 3L))
  ref <- reference_fixture()
  ref$symbol[2] <- "GENEA"
  ambiguous <- auditId("GENEA", ref)
  expect_equal(ambiguous$mapping$status, "ambiguous")
  expect_false(any(ambiguous$candidates$selected))
})

test_that("explicit namespace, case sensitivity and semicolon tokens are respected", {
  x <- auditId(c("genea", "101"), reference_fixture(), input_type = "symbol", ignore_case = FALSE)
  expect_true(all(x$mapping$status == "unmatched"))
  ref <- data.frame(gene_id = c("A", "B"), uniprot = c("P00001; P00002", "P00003"))
  y <- auditId(c("p00002", "P00003", "p0000"), ref, input_type = "uniprot")
  expect_identical(y$mapping$gene_id, c("A", "B", NA_character_))
})

test_that("empty references and inputs have stable output schemas", {
  empty_input <- auditId(character(), reference_fixture())
  expect_equal(nrow(empty_input$mapping), 0L)
  expect_equal(nrow(empty_input$candidates), 0L)
  expect_equal(sum(empty_input$summary$n_input), 0L)
  ref <- reference_fixture()[FALSE, ]
  empty_reference <- auditId(c("GENEA", NA), ref)
  expect_identical(empty_reference$mapping$status, c("unmatched", "missing_input"))
  ref$alias <- NULL
  expect_equal(auditId("GENEA", ref)$mapping$status, "unmatched")
  no_tokens <- data.frame(gene_id = "A", alias = NA_character_)
  expect_equal(auditId("GENEA", no_tokens)$mapping$status, "unmatched")
  expect_true(is.na(empty_reference$metadata$release))
})

test_that("invalid inputs and uncurated reference identities fail clearly", {
  expect_error(auditId(list("A"), reference_fixture()), "vector")
  expect_error(auditId("A", data.frame(symbol = "A")), "gene_id")
  expect_error(auditId("A", data.frame(gene_id = NA, symbol = "A")), "nonempty")
  expect_error(auditId("A", data.frame(gene_id = "A")), "identifier or alias")
  expect_error(auditId("A", reference_fixture(), ignore_case = NA), "TRUE or FALSE")
  expect_error(auditId("A", reference_fixture(), release = c("a", "b")), "scalar")
})

test_that("reference and candidate order cannot silently break ambiguity", {
  ref <- reference_fixture()
  one <- auditId(c("GENEA", "SHARED", "OLD_A"), ref)
  two <- auditId(c("GENEA", "SHARED", "OLD_A"), ref[4:1, ])
  expect_identical(one$mapping$gene_id, two$mapping$gene_id)
  expect_identical(one$mapping$status, two$mapping$status)
})
