test_that("replacements respect snapshot date and species", {
  ids <- c("6248", "6248", "84301")
  ref <- data.frame(kind = "entrezid", key = "84301", entrezid = "84301")
  x <- replacedGeneIds(ids, 1:3, ref, "hsapiens", "2026-10-22")
  expect_identical(x$row, 1:2)
  expect_equal(x$current, rep("84301", 2))
  expect_equal(nrow(replacedGeneIds(ids, 1:3, ref, "hsapiens", "2026-10-21")), 0)
  expect_equal(nrow(replacedGeneIds(ids, 1:3, ref, "mmusculus", "2026-12-02")), 0)
  expect_equal(nrow(replacedGeneIds(ids, 1:3, ref[0, ], "hsapiens", "2026-12-02")), 0)
})

test_that("reverse links require unambiguous nomenclature and respect direct inputs", {
  db <- data.frame(entrezid = "84301", kind = "ensembl",
                   key = c("ENSG00000215695", "ENSG00000197312", "ENSG00000197312"),
                   source = c("NCBI", "HGNC", "NCBI"))
  lookup <- function(x, tag) {
    annotationLinks(list(snapshot = list(tag = tag), tables = list(hsapiens = x)),
                    "hsapiens", "ensembl")
  }
  genes <- data.frame(row = 1:2, entrezid = "84301")
  links <- lookup(db, "single")
  choices <- joinAnnotationLinks(genes, links)
  one <- resolveEnsemblLinks(choices, links, list(), TRUE)
  expect_identical(one$genes$ensembl, rep(db$key[2], 2))
  expect_equal(nrow(one$audit$ensembl_candidates), 4)
  expect_equal(nrow(resolveEnsemblLinks(choices, links, list(), FALSE)$genes), 4)
  explicit <- choices[choices$ensembl == db$key[1], ]
  expect_identical(resolveEnsemblLinks(explicit, links, list(), TRUE)$genes, explicit)
  db$source[1] <- "HGNC"
  tied <- lookup(db, "two")
  expect_equal(nrow(resolveEnsemblLinks(choices, tied, list(), TRUE)$genes), 4)
  collapsed <- collapseGeneRecords(transform(choices, chr = "1", symbol = "DDI2"), "chr")
  expect_true(all(is.na(collapsed$ensembl) & is.na(collapsed$chr)))
  expect_identical(collapsed$symbol, rep("DDI2", 2))
})

test_that("overlapping old and current Entrez members are counted once", {
  local_mocked_bindings(sharedTransId = function(...) {
    structure(data.frame(), mapping_audit = list(history = data.frame(old = "6248", current = "84301")))
  })
  g <- list(organism = "hsapiens", type = "custom",
            geneset = data.frame(term = c("T", "T", "U"), id = c("6248", "84301", "6248")))
  out <- suppressMessages(reconcileEntrezMembers(g))
  expect_identical(out$geneset$id, c("84301", "84301"))
  expect_identical(out$geneset$term, c("T", "U"))
  expect_identical(attr(out, "member_history")$old, "6248")
  attr(g, "enrichment_reference") <- data.frame()
  expect_identical(reconcileEntrezMembers(g), g)
})
