test_that("BED and one-based inputs retain the same interval", {
  peak <- data.frame(chr = "10", start = 112944999, end = 113031000)
  from_bed <- regionInput(peak, "human", "GRCh38", TRUE)
  from_string <- regionInput("chr10:112945000-113031000", "human", "GRCh38", FALSE)
  expect_equal(from_bed, from_string)
  expect_error(regionInput(transform(peak, end = start), "human", "GRCh38", TRUE),
               "Invalid chromosome or interval bounds")
})

test_that("promoter windows follow transcript strand and chromosome bounds", {
  transcripts <- data.frame(name2 = c("A", "B"), strand = c("+", "-"),
                            txStart = c(9, 500), txEnd = c(100, 900))
  x <- subset(regionGenes(transcripts, "chr1", 1, 1000, 1000), type == "Promoter")
  expect_equal(x$start, c(1, 400))
  expect_equal(x$end, c(510, 1000))
  expect_equal(x$target_start, c(10, 900))
})

test_that("PLAC evidence requires TSS and cCRE overlap without reciprocal duplicates", {
  regions <- function(start, end, label = ".") {
    data.frame(V1 = "chr1", V2 = start, V3 = end, V4 = label)
  }
  promoters <- regionRows("Promoter", "TEST:110", "chr1", 1, 610, "RefSeq TSS",
                          gene = "TEST", strand = "+", target_start = 110, target_end = 110)
  study <- list(atac = regions(509, 520), ccre = regions(509, 520),
                plac = regions(c(500, 100, 100), c(600, 200, 200),
                               c("chr1:100-200,1", "chr1:500-600,1", "chr1:600-700,2")))
  links <- function(study, left = 1) {
    subset(regionOpcRows(study, promoters, "chr1", left, 1000), type == "OPC contact")
  }
  paired <- links(study)
  expect_equal(nrow(paired), 1L)
  expect_equal(paired$start, 501)
  expect_equal(paired$target_start, 101)
  expect_equal(links(list(atac = study$atac, ccre = study$ccre, plac = study$plac[1, ])), paired)
  expect_equal(nrow(links(study, 102)), 0L)
})
