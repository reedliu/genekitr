test_that("BED and one-based inputs retain the same interval", {
  peak <- data.frame(chr = "10", start = 112944999, end = 113031000)
  from_bed <- regionInput(peak, "human", "GRCh38", TRUE)
  from_string <- regionInput("chr10:112945000-113031000", "human", "GRCh38", FALSE)
  expect_equal(from_bed, from_string)
  expect_error(regionInput(transform(peak, end = start), "human", "GRCh38", TRUE),
               "Invalid chromosome or interval bounds")
  expect_error(regionInput(transform(peak, chr = NA_character_), "human", "GRCh38", TRUE),
               "Supply a chromosome")
})

test_that("mouse forebrain stages match the catalog and retain independent peaks", {
  catalog <- listBiosamples(source = "region", org = "mouse")
  expect_true(all(catalog$argument == "region"))
  expect_identical(listBiosamples("e16.5", "region", "mouse")$file, "ENCFF477UEA")
  expect_identical(regionStages(c("p0", "e16.5", "P0"), TRUE), c("E16.5", "P0"))
  expect_error(regionStages("E17.5", TRUE), "Unknown mouse forebrain stage")
  tracks <- regionForebrainTracks()
  expect_identical(names(tracks), catalog$stage)
  x <- regionForebrainRows(tracks, "E16.5", "chr19", 55705188, 55947091)
  expect_equal(nrow(x), 6L)
  expect_true(all(x$source == "ENCODE ENCSR836PUC"))
  expect_equal(nrow(regionForebrainRows(tracks, "P0", "chr19", 1L, 30L)), 0L)
})

test_that("equivalent query windows share a fetch and preserve input labels", {
  calls <- 0L
  testthat::local_mocked_bindings(
    .package = "genekitr",
    regionChromSizes = function(genome) c(chr19 = 1000),
    regionUcscRead = function(genome, queries) {
      calls <<- calls + nrow(queries)
      rep(list(data.frame()), nrow(queries))
    }
  )
  x <- genRegion(c("chr19:1-30", "19:2-31"), org = "mouse", stage = "P0")
  expect_identical(calls, 1L)
  expect_identical(x$query, c("chr19:1-30", "19:2-31"))
  expect_equal(x$start, c(1, 2))
  expect_error(plotRegion(x), "chr19:1-30, 19:2-31")
  p <- plotRegion(x, query = "19:2-31")
  expect_identical(ggplot2::get_labs(p)$x, "chr19 position (bp)")
  expect_true("P0 ATAC (0)" %in% ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y$get_labels())
})

test_that("merged UCSC data respect the original windows and track boundaries", {
  windows <- data.frame(track = c("cCREregistry", "ncbiRefSeq", "cCREregistry", "cCREregistry"),
                        chr = c("chr1", "chr1", "chr1", "chr2"),
                        left = c(201, 100, 100, 100), right = c(300, 201, 201, 201))
  testthat::local_mocked_bindings(
    .package = "genekitr",
    regionUcscRead = function(genome, queries) {
      expect_equal(nrow(queries), 3)
      expect_equal(queries$right[queries$track == "cCREregistry" & queries$chr == "chr1"], 300)
      lapply(seq_len(nrow(queries)), function(i) {
        if (queries$track[i] == "ncbiRefSeq" || queries$chr[i] == "chr2") return(data.frame())
        data.frame(chromStart = c(98, 197, 201, 299), chromEnd = c(100, 201, 205, 301))
      })
    }
  )
  actual <- regionUcscBatch("hg38", windows)
  expect_equal(actual[[1L]]$chromStart, c(197, 201, 299))
  expect_equal(actual[[3L]]$chromStart, c(98, 197))
  expect_equal(nrow(actual[[2L]]), 0)
  expect_equal(nrow(actual[[4L]]), 0)
})

test_that("incomplete merged UCSC tracks retry the original windows", {
  windows <- data.frame(track = "cCREregistry", chr = "chr1", left = c(100, 200), right = c(250, 350))
  attempts <- list()
  testthat::local_mocked_bindings(
    .package = "genekitr",
    regionUcscRead = function(genome, queries) {
      attempts[[length(attempts) + 1L]] <<- queries
      if (nrow(queries) == 1L) return(list(NULL))
      lapply(queries$left, function(left) data.frame(chromStart = left))
    }
  )
  actual <- regionUcscBatch("hg38", windows)
  expect_equal(attempts[[1L]]$right, 350)
  expect_equal(attempts[[2L]], windows)
  expect_equal(vapply(actual, function(x) x$chromStart, numeric(1)), windows$left)
})

test_that("promoter windows follow transcript strand and chromosome bounds", {
  transcripts <- data.frame(name2 = c("A", "B"), strand = c("+", "-"),
                            txStart = c(9, 500), txEnd = c(100, 900))
  x <- subset(regionGenes(transcripts, "chr1", 1, 1000, 1000), type == "Promoter")
  expect_equal(x$start, c(1, 400))
  expect_equal(x$end, c(510, 1000))
  expect_equal(x$target_start, c(10, 900))
})

test_that("BEDPE imports are strand-agnostic and preserve experimental status", {
  contacts <- data.frame(chr1 = c("1", "chr1", "chr1"), start1 = c(299, 99, 299),
                         end1 = c(310, 110, 310), chr2 = c("chr1", "1", "chr2"),
                         start2 = c(99, 299, 99), end2 = c(110, 310, 110))
  info <- list(assembly = "GRCh38", cell = "K562", source = "Contact study", resolution_bp = 10)
  expect_error(genRegion("chr1:305-307", contacts = contacts,
                         contact_info = modifyList(info, list(assembly = "GRCh37"))), "must match")
  expect_error(regionContactInput(transform(contacts, end1 = start1), info, "GRCh38"),
               "greater than")

  testthat::local_mocked_bindings(
    .package = "genekitr",
    regionChromSizes = function(genome) c(chr1 = 1000, chr2 = 1000),
    regionUcscBatch = function(genome, windows) {
      list(data.frame(name2 = c("A", "B", "C"), strand = c("+", "-", "+"),
                      txStart = c(99, 95, 200), txEnd = c(200, 110, 250)),
           data.frame())
    }
  )
  x <- genRegion("chr1:305-307", flank = 210, contacts = contacts, contact_info = info)
  evidence <- subset(x, type == "Contact")
  expect_setequal(evidence$gene, c("A", "B"))
  expect_equal(nrow(evidence), 2)
  expect_equal(unique(evidence$target_start), 100)
  expect_equal(attr(x, "provenance")$contact_info$trans_pairs, 1)
  expect_s3_class(plotRegion(x), "ggplot")

  had <- data.frame(element = "chr1:305-307", gene = c("A", "C"), hit = c(FALSE, TRUE))
  y <- genLink(x, compare_tss = FALSE, elements = "input", tested = had)
  expect_equal(y$selection[match(c("A", "B", "C"), y$gene)], c("Tied first", "Tied first", "Other"))
  expect_equal(y$test_status[match(c("A", "B", "C"), y$gene)], c("Non-hit", "Not in table", "Hit"))
  expect_true(all(y$shared_contact[y$gene %in% c("A", "B")]))
  expect_true(all(y$annotation_status == "Skipped"))
  context <- genContext("A", links = y)
  expect_equal(context$sources$cell, "K562")
  expect_equal(context$regulatory$candidates$test_status, "Non-hit")
  expect_equal(nrow(context$regulatory$evidence), 1)
  expect_error(genContext("A", links = y, org = "mouse"), "species")
  expect_error(genLink(x, tested = rbind(had, transform(had, hit = !hit))), "Conflicting")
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

test_that("OPC methylation preserves strand-specific coverage and BED boundaries", {
  lines <- c("chr10\t99\t100\tCG\t0\t+\t15", "chr10\t100\t101\tCG\t1\t-\t10")
  sites <- regionOpcCpgRows(lines, "chr10", 100L, 100L)
  expect_identical(sites$start, 100L)
  expect_identical(sites$end, 100L)
  expect_identical(sites$methylation, 0)
  expect_identical(sites$coverage, 15L)
  expect_identical(sites$strand, "+")
  expect_equal(nrow(regionOpcCpgRows(character(), "chr10", 1L, 5L)), 0L)
  expect_error(genRegion("Tcf7l2", org = "mouse", cpg = TRUE), "Use cpg = TRUE with cell")
})
