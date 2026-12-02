test_that("marker searches rank same-tissue genes and retain database labels", {
  panglao <- tempfile(fileext = ".tsv.gz")
  cellmarker <- tempfile(fileext = ".gmt")
  on.exit(unlink(c(panglao, cellmarker)))
  gz <- gzfile(panglao, "wt")
  writeLines(c(
    "species\tofficial gene symbol\tcell type\tnicknames\torgan",
    "Mm Hs\tP2RY12\tMicroglia\tP2Y12\tBrain",
    "Mm Hs\tP2RY12\tPlatelets\tP2Y12\tBlood",
    "Mm\tTMEM119\tMicroglia\tNA\tBrain"
  ), gz)
  close(gz)
  writeLines(c(
    "Microglial Cell Brain Mouse\t\tTMEM119",
    "Homeostatic Microglial Cell Brain Mouse\t\tP2RY12",
    "Platelet Brain Mouse\t\tP2RY12",
    "Microglial Cell Unknown Anatomy Mouse\t\tP2RY12",
    "Microglial Cell Brain Human\t\tPTPRC"
  ), cellmarker)
  testthat::local_mocked_bindings(markerArchive = function(source) {
    if (source$source == "PanglaoDB") panglao else cellmarker
  })
  x <- cellMarker("p2y12, Tmem119", org = "mouse", tissue = "脑")
  expect_identical(x$queries$gene, c("P2RY12", "TMEM119"))
  expect_identical(x$candidates$cell_type[1], "microglia")
  expect_identical(x$candidates$genes_in_tissue[1], 2L)
  expect_identical(x$candidates$shared_genes_in_tissue[1], 1L)
  expect_identical(subset(x$candidates, cell_type == "platelet")$shared_tissues, "")
  expect_true("homeostatic microglial cell" %in% x$candidates$cell_type)
  expect_true("Microglial Cell Brain Mouse" %in% x$evidence$original_label)
  expect_true("Platelets" %in% x$other_tissues$original_label)
  expect_true(anyNA(x$other_tissues$tissue))
  expect_equal(nrow(cellMarker("TMEM119")$evidence), 0)
  expect_false(any(cellMarker("P2RY12")$evidence$gene == "PTPRC"))
  expect_error(cellMarker("P2RY12", tissue = "undefined"), "one tissue")
})

test_that("same-tissue counts do not combine evidence across tissues", {
  records <- data.frame(cell_type = rep("microglia", 5),
                        gene = c("A", "B", "A", "A", "C"),
                        tissue = c("brain", "brain", "blood", "blood", NA),
                        source = c("PanglaoDB", "PanglaoDB", "PanglaoDB", "CellMarker", "CellMarker"))
  best <- rankMarkerCells(records)
  expect_identical(best$tissue_support, "brain (A, B)")
  expect_identical(best$genes_in_tissue, 2L)
  expect_identical(best$shared_genes_in_tissue, 0L)
  expect_identical(best$same_tissue_catalogues, 1L)
  expect_identical(best$shared_tissues, "blood")
  expect_identical(rankMarkerCells(records[5, ])$genes_in_tissue, 0L)
})

test_that("the marker report handles unavailable catalogues and escapes labels", {
  testthat::local_mocked_bindings(readMarkerSource = function(source, org) {
    if (source$source == "PanglaoDB") stop("Download failed")
    data.frame(source = "CellMarker", gene = "A", cell_type = "<cell>",
               tissue = "brain", original_label = "<script>", original_tissue = "Brain",
               aliases = NA_character_)
  })
  x <- cellMarker(c("A", "<unknown>"))
  expect_identical(x$sources$status, c("unavailable", "available"))
  expect_identical(x$queries$candidate_types, c(1L, 0L))
  expect_output(print(x), "未能读取 PanglaoDB")
  path <- writeMarkerReport(x)
  on.exit(unlink(path))
  html <- paste(readLines(path, encoding = "UTF-8"), collapse = "\n")
  expect_match(html, "&lt;script&gt;", fixed = TRUE)
  expect_match(html, "&lt;unknown&gt;", fixed = TRUE)
  expect_false(grepl("<script>", html, fixed = TRUE))
  expect_length(xml2::xml_find_all(xml2::read_html(path), "//details[@class='candidate']"), 1)
})
