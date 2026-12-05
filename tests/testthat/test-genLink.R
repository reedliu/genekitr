link_test_region <- function(cell = "OPC", contacts = TRUE) {
  query <- "chr10:100-300"
  rows <- dplyr::bind_rows(
    regionRows("Promoter", c("Near:250", "Far:275", "Far:290", "AlsoNear:150"), "chr10",
               c(240, 265, 280, 140), c(260, 285, 300, 160), "RefSeq",
               gene = c("Near", "Far", "Far", "AlsoNear"),
               target_start = c(250, 275, 290, 150), target_end = c(250, 275, 290, 150)),
    regionRows("cCRE", c("edge", "distal"), "chr10",
               c(199, 204), c(201, 208), "ENCODE4"),
    if (contacts) {
      regionRows("OPC contact", c("far", "near", "near-duplicate"), "chr10", c(201, 181, 181),
                 c(220, 200, 200), "PLAC-seq", gene = c("Far", "Near", "Near"),
                 target_start = c(290, 240, 240), target_end = c(300, 260, 260))
    }
  )
  rows$query <- query
  attr(rows, "regions") <- data.frame(query = query, chr = "chr10", start = 100, end = 300,
                                     left = 100, right = 300)
  attr(rows, "provenance") <- list(assembly = "GRCh38", cell = cell, study = if (!is.null(cell)) "study")
  rows
}

test_that("genLink keeps ties and traces the alternate TSS for recorded contacts", {
  links <- genLink(link_test_region())
  edge <- subset(links, element == "edge")
  expect_setequal(edge$gene[edge$priority == 1L], c("Near", "Far"))
  expect_setequal(edge$gene[edge$nearest], c("Near", "AlsoNear"))
  distal <- subset(links, element == "distal")
  expect_identical(distal$gene[distal$priority == 1L], "Far")
  expect_equal(distal$tss[distal$gene == "Far"], 275)
  ev <- attr(links, "evidence")
  expect_equal(ev$tss[ev$element == "distal"], 290)
  expect_equal(ev$overlap_bp[ev$element == "edge" & ev$gene == "Far"], 1)
  expect_equal(sum(ev$element == "edge" & ev$gene == "Near"), 1)
  expect_s3_class(plotLink(links), "ggplot")
})

test_that("genLink distinguishes missing records from unavailable tracks", {
  x <- link_test_region(contacts = FALSE)
  queried <- genLink(x)
  unavailable <- genLink(link_test_region(cell = NULL, contacts = FALSE))
  expect_equal(unique(queried$contact), "No record")
  expect_equal(unique(unavailable$contact), "Unavailable")
  expect_equal(unavailable$nearest, unavailable$priority == 1L)
  expect_error(genLink(x, assembly = "GRCm39"), "must match")
  expect_error(genLink("rs1"), "annotateSnp")
  expect_message(empty <- genLink(x[x$type == "Promoter", ]), "No overlapping")
  expect_equal(nrow(empty), 0L)
  expect_equal(nrow(attr(empty, "evidence")), 0L)
})
