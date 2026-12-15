test_that("symbol aliases resolve independently of other IDs and row order", {
  local_mocked_bindings(convertGeneIds = function(id, ...) {
    expect_false(any(id %in% c("TP53", "EGFR")))
    data.frame(input_id = c("P53", "1956", "OTHER", "shared", "shared"),
               symbol = c("TP53", "EGFR", "OTHER", "TP53", "EGFR"))
  })
  ctx <- enrichmentIdContext(structure(list(type = "custom", organism = "human"),
                                      annotation = list(id_type = "SYMBOL")), c("TP53", "EGFR"))
  for (ids in list(c("P53", "EGFR"), c("P53", "1956"), c("TP53", "EGFR"))) {
    expect_equal(enrichmentMapIds(ids, ctx)$gene_id, c("TP53", "EGFR"))
    expect_equal(enrichmentMapIds(rev(ids), ctx)$gene_id, c("EGFR", "TP53"))
  }
  x <- enrichmentMapIds(c("EGFR", "shared", "OTHER"), ctx)
  expect_equal(x$status[2], "ambiguous")
  expect_false(any(x$in_gene_set[-1]))
})

test_that("conversion targets are complete names", {
  for (to in list("e", ".", "", "ent", "[]", NA_character_, NULL, c("symbol","e")))
    expect_error(transId("TP53", to), "transTo")
})
