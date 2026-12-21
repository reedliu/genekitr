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
  short <- summary(links)
  expect_identical(short$refseq_first, c("Far, Near", "Far"))
  expect_output(print(links), "Regulatory elements")
  expect_identical(summary(edge)$element, "edge")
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

test_that("genLink reranks a promoter across a bin boundary and preserves the two models", {
  region <- link_test_region()
  models <- function(name2, start, end) {
    data.frame(name2, strand = "-", txStart = start, txEnd = end, exonCount = 2L,
               exonStarts = paste0(start, ",232,"), exonEnds = paste0("225,", end, ","))
  }
  ref <- rbind(models("Near", 220, 250), models("Far", 280, 290))
  ref$exonStarts[2L] <- "280,286,"
  ref$exonEnds[2L] <- "284,290,"
  alternate <- ref
  alternate$name2[1L] <- "ENSG00000000001"
  alternate$txEnd[1L] <- 291L
  alternate$exonEnds[1L] <- "225,291,"
  anchors <- data.frame(tss_start = c(290, 240), tss_end = c(300, 260),
                        start = c(201, 181), end = c(220, 200))
  attr(region, "link_inputs") <- list("chr10 100 300" = list(refseq = ref, anchors = anchors))
  local_mocked_bindings(regionUcscBatch = function(genome, windows) {
    expect_identical(windows$track, "wgEncodeGencodeBasicV49")
    list(alternate)
  })
  expect_message(x <- genLink(region), "differ between RefSeq and GENCODE")
  ref_distal <- subset(x, element == "distal" & gene == "Near")
  expect_equal(ref_distal$priority_gencode, 1L)
  expect_true(ref_distal$tss_sensitive)
  expect_false(ref_distal$shared_contact)
  alt <- attr(x, "gencode")
  expect_true(all(subset(alt, element == "distal")$shared_contact))
  mapping <- attr(alt, "model_matches")
  expect_identical(mapping$match[mapping$refseq_gene == "Near"], "Shared splice junction")
  expect_setequal(subset(attr(alt, "evidence"), element == "distal")$tss, c(290, 291))
  comparison <- subset(summary(x), element == "distal")
  expect_match(comparison$gencode_first, "ENSG00000000001")
  expect_match(comparison$gencode_first_aligned, "Near")
  expect_identical(comparison$gencode_basis, "Contact")
  context <- contextLinkEvidence(x, "Near", attr(x, "provenance"))$data
  expect_identical(subset(context$shared, element == "distal")$gene, "Far")
  expect_identical(subset(context$models, refseq_gene == "Near")$gencode_gene, "ENSG00000000001")
  expect_s3_class(plotLink(x, element = "distal", annotation = "gencode"), "ggplot")
  expect_null(attr(genLink(region, compare_tss = FALSE), "gencode"))

  snapshot <- attr(x, "gencode_input")
  expect_identical(attr(snapshot, "track"), "wgEncodeGencodeBasicV49")
  expect_identical(attr(x, "provenance")$alternate_tss_retrieved, attr(snapshot, "retrieved"))
  requests <- 0L
  local_mocked_bindings(regionUcscBatch = function(...) {
    requests <<- requests + 1L
    stop("Connection unavailable")
  })
  expect_message(replay <- genLink(region, gencode_input = snapshot), "differ between RefSeq and GENCODE")
  expect_identical(replay, x)
  wrong_window <- snapshot
  names(wrong_window) <- "chr10 200 300"
  expect_error(genLink(region, gencode_input = wrong_window), "saved region windows")
  expect_identical(requests, 0L)
  expect_message(fallback <- genLink(region), "GENCODE comparison unavailable")
  expect_null(attr(fallback, "gencode"))
})

test_that("ambiguous splice matches remain separate", {
  ref <- data.frame(name2 = "Near", strand = "-", txStart = 10L, txEnd = 60L, exonCount = 2L,
                    exonStarts = "10,40,", exonEnds = "20,60,")
  alt <- ref[rep(1L, 2L), ]
  alt$name2 <- c("GENCODE1", "GENCODE2")
  expect_equal(nrow(linkMatchGenes(ref, alt)), 0L)
  expect_equal(nrow(linkMatchGenes(ref, transform(alt[1L, ], strand = "+"))), 0L)
})
