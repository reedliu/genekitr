test_that("GTEx batches preserve row order, duplicates, and source values", {
  path <- tempfile(fileext = ".gct.gz")
  on.exit(unlink(path))
  gz <- gzfile(path, "wt")
  writeLines(c("#1.2", "2\t2", "Name\tDescription\tLiver\tBrain - Cortex",
               "ENSG00000000001.2\tA\t0\t3.5",
               "ENSG00000000002.4\tB\t5.25\t1"), gz)
  close(gz)
  testthat::local_mocked_bindings(exprArchive = function(atlas) path)
  ids <- c("b", "ENSG00000000001.6", "unknown", NA, "B")
  expect_message(simple <- genExpr(ids, atlas = "gtex"), "GTEx v8 \\(TPM\\)")
  expect_message(genExpr(ids, atlas = "gtex"), "No expression profile in gtex for unknown")
  expect_message(genExpr(ids, atlas = "gtex"), "Skipped 1 missing or blank gene ID")
  expect_identical(class(simple), "data.frame")
  expect_named(simple, c("gene", "group", "expression"))
  expect_equal(simple$expression, c(5.25, 1, 0, 3.5, 5.25, 1))
  expect_identical(suppressMessages(geneExpr(ids, atlas = "gtex")), simple)
  full <- suppressMessages(genExpr(ids, atlas = "gtex", output = "full"))
  expect_named(full, c("input_id", "gene", "group", "expression"))
  expect_identical(full[names(simple)], simple)
  expect_identical(full$input_id, rep(ids[c(1, 2, 5)], each = 2L))
  expect_identical(genExpr("A", atlas = "gtex", output = "full"),
                   genExpr("A", atlas = "gtex"))
  status <- genExpr(ids, atlas = "gtex", output = "status")
  expect_identical(status$status, c("available", "available", "not_found", "missing_input", "available"))
  expect_equal(genExpr(ids, atlas = "gtex", output = "sources")$release, "GTEx v8")
  peaks <- subset(suppressMessages(genExpr(ids, atlas = "gtex", output = "top")), rank == 1L)
  expect_identical(peaks$group, c("Liver", "Brain - Cortex", "Liver"))
  expect_identical(peaks$groups_measured, rep(2L, 3L))
  expect_identical(peaks$groups_at_half_peak, rep(1L, 3L))
  expect_false(any(c("input_row", "unit", "atlas", "tissue", "detected_fraction") %in% names(peaks)))
})

test_that("TCGA batches summarize samples within their reported types", {
  sample_ids <- c("A", "B", "C")
  testthat::local_mocked_bindings(
    contextJson = function(...) data.frame(sampleId = sample_ids,
                                          sampleType = c("Tumor", "Tumor", "Normal")),
    exprPortalPost = function(path, payload, query = NULL) {
      if (path == "genes/fetch") {
        return(data.frame(entrezGeneId = 7157L, hugoGeneSymbol = "TP53"))
      }
      expect_equal(as.integer(payload$entrezGeneIds), 7157L)
      data.frame(sampleId = sample_ids, patientId = c("D1", "D1", "D2"),
                 entrezGeneId = 7157L, value = c(2, 6, 1))
    }
  )
  x <- genExpr(c("7157", "TP53"), atlas = "tcga",
                study = "brca_tcga_pan_can_atlas_2018", output = "full")
  tumor <- subset(x, group == "Tumor")
  expect_equal(tumor$expression, c(4, 4))
  expect_equal(tumor$q25, c(3, 3))
  expect_identical(tumor$n, c(2L, 2L))
  expect_identical(tumor$donors, c(1L, 1L))
  expect_error(genExpr("TP53", atlas = "tcga", study = "../other"), "PanCancer Atlas")
})

test_that("TCGA defaults to Xena and filters by cancer without pooling sample types", {
  samples <- data.frame(sample_id = c("A", "B", "C"), cancer = c("BRCA", "BRCA", "LUAD"),
                        sample_type = c("Primary Tumor", "Solid Tissue Normal", "Primary Tumor"),
                        donor = c("D1", "D1", "D2"))
  requested <- NULL
  testthat::local_mocked_bindings(
    exprXenaSamples = function() samples,
    exprXenaFetch = function(dataset, samples, fields) {
      requested <<- samples
      expect_identical(dataset, exprXenaDataset)
      lapply(fields, function(field) {
        if (field == "UNKNOWN") rep("NaN", length(samples)) else c(A = 8, B = 4, C = 12)[samples]
      })
    }
  )
  x <- suppressMessages(genExpr(c("TP53", "UNKNOWN"), atlas = "tcga", output = "full"))
  expect_identical(requested, samples$sample_id)
  expect_identical(genExpr(c("TP53", "UNKNOWN"), atlas = "tcga", output = "status")$status,
                   c("available", "not_found"))
  expect_identical(x$group, c("BRCA", "BRCA", "LUAD"))
  expect_identical(x$sample_type, samples$sample_type)
  expect_equal(x$expression, c(8, 4, 12))
  expect_named(x, c("gene", "group", "sample_type", "expression", "q25", "q75", "n", "donors"))
  y <- genExpr("TP53", atlas = "tcga", study = "luad")
  expect_identical(requested, "C")
  expect_named(y, c("gene", "cancer", "tumor", "tcga_normal"))
  expect_identical(y$cancer, "LUAD")
  expect_equal(y$tumor, 12)
  expect_true(is.na(y$tcga_normal))
  adjacent <- suppressMessages(genExpr("TP53", atlas = "tcga", study = "BRCA", condition = "adjacent"))
  expect_identical(adjacent$condition, "adjacent")
  expect_identical(adjacent$sample_type, "Solid Tissue Normal")
  expect_equal(adjacent$expression, 4)
  expect_equal(nrow(suppressMessages(genExpr("TP53", atlas = "tcga", study = "BRCA",
                                             condition = "normal"))), 0L)
  aliases <- genExpr("TP53", atlas = c("tumor", "tcga"), study = "LUAD")
  expect_identical(aliases, y)
  contrast <- genExpr("TP53", atlas = "tcga", output = "contrast")
  expect_identical(contrast$status, c("few_donors", "no_normal"))
  expect_identical(contrast$paired_status, c("few_pairs", "no_pairs"))
  expect_equal(contrast$paired_delta, c(4, NA_real_))
  expect_identical(contrast$opposite_direction, c(FALSE, NA))
})

test_that("TCGA contrast weights donors equally and excludes other sample types", {
  sample_types <- c(rep("Primary Tumor", 4), rep("Solid Tissue Normal", 3), "Metastatic")
  samples <- data.frame(cancer = "BRCA", sample_type = sample_types,
                        donor = c("A", "A", "A", "B", "A", "A", "C", "A"),
                        sample_id = letters[seq_along(sample_types)])
  testthat::local_mocked_bindings(
    exprXenaSamples = function() samples,
    exprXenaFetch = function(...) list(c(10, 14, 16, 6, 2, 4, 3, 200))
  )
  x <- genExpr("TP53", atlas = "tcga", output = "contrast")
  expect_equal(x$tumor_median, 10)
  expect_equal(x$normal_median, 3)
  expect_equal(x$delta, 7)
  expect_identical(x$tumor_donors, 2L)
  expect_identical(x$normal_donors, 2L)
  expect_identical(x$paired_donors, 1L)
  expect_equal(x$paired_delta, 11)
  discordant <- exprXenaContrast(c(2, 2, 2, 20, 6, 6, 6, 200), samples, 1L,
                               "TP53", "TP53",
                               genExpr("TP53", atlas = "tcga", output = "full"))
  expect_true(discordant$opposite_direction)
})

test_that("Toil compares distinct donor groups and preserves missing controls", {
  samples <- data.frame(
    sample_id = letters[1:10],
    cancer = c(rep("LUAD", 5), "UVM", rep(NA_character_, 4)),
    tissue = c(rep(NA_character_, 6), "Lung", "Lung", "Lung", "Liver"),
    sample_type = c(rep("Primary Tumor", 2), rep("Solid Tissue Normal", 2),
                    "Metastatic", "Primary Tumor", rep("Normal Tissue", 4)),
    cohort = c(rep("TCGA", 6), rep("GTEx", 4)),
    donor = c("T1", "T2", "T1", "T3", "T4", "T5", "G1", "G1", "G2", "G3")
  )
  values <- setNames(c(4, 8, 6, 10, 90, 5, 1, 3, 4, 120), samples$sample_id)
  testthat::local_mocked_bindings(
    exprToilSamples = function() samples,
    exprToilGenes = function(ids) data.frame(id = "ENSG00000000001.1", gene = "A"),
    exprXenaFetch = function(dataset, samples, fields, host) {
      expect_identical(dataset, exprToilDataset)
      expect_identical(host, exprToilHost)
      expect_false("j" %in% samples)
      list(unname(values[samples]))
    }
  )
  study <- c("LUAD", "UVM")
  expect_identical(genExpr("A", study = study, output = "status")$status, "available")
  contrast <- genExpr("A", study = study, output = "contrast")
  expect_identical(contrast$gtex_tissue, c("Lung", NA_character_))
  expect_equal(contrast$delta, c(-2, NA_real_))
  expect_equal(contrast$paired_delta, c(-2, NA_real_))
  expect_equal(contrast$gtex_delta, c(3, NA_real_))
  expect_identical(contrast$gtex_donors, c(2L, 0L))
  expect_identical(contrast$gtex_status, c("few_donors", "no_gtex_tissue"))
  expect_identical(contrast$direction, c("opposite_directions", "unavailable"))
  full <- genExpr("A", study = study, output = "full")
  expect_named(full, c("gene", "group", "cohort", "sample_type", "expression",
                       "q25", "q75", "n", "donors"))
  expect_identical(genExpr("A", study = study, output = "data"), full)
  expect_message(legacy <- genExpr("A", study = study, output = "list"),
                 "now returns the full expression data frame")
  expect_identical(legacy, full)
  simple <- genExpr("A", study = study, output = "simple")
  expect_identical(genExpr("A"), simple)
  expect_named(simple, c("gene", "cancer", "tumor", "tcga_normal", "gtex_normal"))
  expect_equal(simple$tumor, c(6, 5))
  expect_equal(simple$tcga_normal, c(8, NA_real_))
  expect_equal(simple$gtex_normal, c(3, NA_real_))
})

test_that("empty comparison tables retain Toil columns and report provider errors", {
  testthat::local_mocked_bindings(exprToil = function(...) stop("Lookup failed"))
  expect_message(result <- genExpr("A", atlas = "toil", output = "contrast"), "Lookup failed")
  expect_s3_class(result, "data.frame")
  expect_equal(nrow(result), 0L)
  expect_true(all(c("paired_delta", "gtex_delta", "direction") %in% names(result)))
  expect_false(any(c("atlas", "input_row", "unit") %in% names(result)))
})

test_that("plotExpr uses Toil donor values and keeps the selected groups and cancers", {
  samples <- data.frame(
    sample_id = letters[1:8],
    cancer = c("LUAD", "LUAD", "LUAD", "LUSC", NA, NA, NA, NA),
    tissue = c(rep(NA_character_, 4), "Lung", "Lung", "Lung", "Liver"),
    sample_type = c("Primary Tumor", "Solid Tissue Normal", "Metastatic",
                    "Primary Tumor", rep("Normal Tissue", 4)),
    cohort = c(rep("TCGA", 4), rep("GTEx", 4)),
    donor = c("T1", "T1", "T2", "T3", "G1", "G1", "G2", "G3")
  )
  values <- setNames(c(4, 6, 90, 8, 1, 3, -4, 120), samples$sample_id)
  testthat::local_mocked_bindings(
    exprToilSamples = function() samples,
    exprToilGenes = function(ids) data.frame(id = "ENSG00000000001.1", gene = "A"),
    exprXenaFetch = function(dataset, samples, fields, host) {
      expect_false(any(c("b", "c", "h") %in% samples))
      list(unname(values[samples]))
    }
  )
  p <- plotExpr("A", study = c("LUSC", "LUAD"), group = c("tumor", "gtex_normal"))
  expect_identical(levels(p$data$group), c("tumor", "gtex_normal"))
  expect_equal(subset(p$data, group == "gtex_normal" & donor == "G1")$expression, c(2, 2))
  expect_equal(subset(p$data, group == "gtex_normal" & donor == "G2")$expression, c(-4, -4))
  expect_equal(nrow(p$data), 6L)
  expect_true(all(subset(p$data, cancer == "LUSC")$position > subset(p$data, cancer == "LUAD")$position))
  expect_no_warning(ggplot2::ggplot_build(p))
  expect_equal(nrow(plotExpr("A", study = "LUAD", group = "gtex_normal")$data), 2L)
})

test_that("plotExpr uses the Pan-Cancer Atlas matrix and scale for atlas tcga", {
  samples <- data.frame(sample_id = c("A", "B", "C"), cancer = "LUAD",
                        sample_type = c("Primary Tumor", "Solid Tissue Normal", "Metastatic"),
                        donor = c("D1", "D1", "D2"))
  values <- c(A = 8, B = 4, C = 12)
  testthat::local_mocked_bindings(
    exprXenaSamples = function() samples,
    exprXenaFetch = function(dataset, samples, fields) {
      expect_identical(dataset, exprXenaDataset)
      expect_identical(fields, "TFAP2A")
      list(unname(values[samples]))
    }
  )
  p <- plotExpr("TFAP2A", atlas = "tcga")
  expect_identical(p$labels$x, exprXenaUnit)
  expect_match(p$labels$caption, "TCGA Pan-Cancer Atlas", fixed = TRUE)
  expect_identical(levels(p$data$group), c("tumor", "tcga_normal"))
  expect_equal(p$data$expression[match(c("tumor", "tcga_normal"), p$data$group)], c(8, 4))
  expect_error(plotExpr("TFAP2A", group = "gtex_normal", atlas = "tcga"), 'atlas = "toil"')
})

test_that("single-cell expression supports versioned IDs, ties and zero profiles", {
  testthat::skip_if(Sys.which("zip") == "", "The fixture requires the zip utility.")
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  archive <- file.path(directory, "fixture.zip")
  tsv <- file.path(directory, "rna_single_cell_type.tsv")
  lines <- c("Gene\tGene name\tCell type\tnCPM",
             "ENSG00000000001\tA\tt-cells\t8",
             "ENSG00000000001\tA\tb-cells\t8",
             "ENSG00000000001\tA\tmonocytes\t4",
             "ENSG00000000001\tA\tneutrophils\t1",
             "ENSG00000000002\tB\tt-cells\t0",
             "ENSG00000000002\tB\tb-cells\t0")
  writeLines(lines, tsv)
  utils::zip(archive, tsv, flags = "-jq")
  testthat::local_mocked_bindings(exprArchive = function(atlas) archive)
  ids <- "ENSG00000000001.1, B\nunknown"
  status <- genExpr(ids, atlas = "cell", output = "status")
  top <- suppressMessages(genExpr(ids, atlas = "cell", output = "top"))
  expect_identical(status$status, c("available", "available", "not_found"))
  expect_identical(top$rank, c(1L, 1L, 3L, NA_integer_))
  expect_identical(top$groups_at_half_peak, c(3L, 3L, 3L, 0L))
  expect_identical(top$group, c("b-cells", "t-cells", "monocytes", NA_character_))
  x <- suppressMessages(genExpr(ids, atlas = "cell"))
  large <- suppressMessages(genExpr(c("ENSG00000000001.1", "B", paste0("unknown", 1:40)),
                                     atlas = "cell"))
  expect_identical(large, x)
  expect_equal(x$expression, c(8, 8, 4, 1, 0, 0))
})

test_that("DICE compares the same naive T-cell type before and after activation", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  files <- file.path(directory, c("dice.csv", "symbols.zip"))
  dice <- data.frame(gene = c("ENSG00000000001", "ENSG00000000002"))
  for (i in 1:2) {
    dice[[exprDiceGroups("resting")[i]]] <- c(0, 2)
    dice[[exprDiceGroups("activated")[i]]] <- c(4, 6)
  }
  utils::write.csv(dice, files[1L], row.names = FALSE, quote = TRUE)
  # Reuse the atlas's zip member name for the gene symbol fixture.
  testthat::skip_if(Sys.which("zip") == "", "The fixture requires the zip utility.")
  symbol_table <- file.path(directory, "rna_immune_cell_schmiedel.tsv")
  writeLines(c("Gene\tGene name", "ENSG00000000001\tA", "ENSG00000000002\tB"), symbol_table)
  utils::zip(files[2L], symbol_table, flags = "-jq")
  testthat::local_mocked_bindings(exprArchive = function(atlas) {
    files[match(atlas, c("dice", "dice_symbols"))]
  })
  ids <- c("A", "ENSG00000000002.3", "unknown")
  expect_identical(genExpr(ids, atlas = "dice", output = "status")$status,
                   c("available", "available", "not_found"))
  activation <- suppressMessages(genExpr(ids, atlas = "dice", output = "activation"))
  expect_identical(activation$gene, c("A", "A", "B", "B"))
  expect_equal(activation$fold_change, c(NA_real_, NA_real_, 3, 3))
  expect_equal(activation$delta, rep(4, 4))
  x <- suppressMessages(genExpr(ids, atlas = "dice", output = "full"))
  expect_named(x, c("input_id", "gene", "group", "expression"))
})

test_that("fetal cell profiles align detection by gene and organ-specific group", {
  files <- setNames(replicate(3L, tempfile(fileext = ".csv.gz")),
                    c("fetal_genes", "fetal", "fetal_detection"))
  on.exit(unlink(files))
  write_gzip <- function(file, lines) {
    fi <- gzfile(file, "wt")
    on.exit(close(fi))
    writeLines(lines, fi)
  }
  write_gzip(files[["fetal_genes"]], c("gene_id,gene_type,gene_short_name",
                                     "ENSG00000000001.2,coding,A", "ENSG00000000002.1,coding,B"))
  write_gzip(files[["fetal"]], c("RowID,Lung-Myeloid cells,Heart-Myeloid cells,Heart-Stromal cells",
                               "ENSG00000000001.2,80,12,1", "ENSG00000000002.1,5,0,7"))
  write_gzip(files[["fetal_detection"]],
             c("RowID,Heart-Stromal cells,Lung-Myeloid cells,Heart-Myeloid cells",
               "ENSG00000000002.1,0.25,0.04,0", "ENSG00000000001.2,0.01,0.2,0.6"))
  testthat::local_mocked_bindings(exprArchive = function(atlas) files[[atlas]])
  ids <- c("A", "ENSG00000000002.8")
  x <- genExpr(ids, atlas = "fetal", tissue = "heart")
  expect_identical(x$tissue, rep("Heart", 4))
  expect_equal(x$detected_fraction, c(0.6, 0.01, 0, 0.25))
  full <- genExpr(ids, atlas = "fetal", tissue = "heart", output = "full")
  expect_named(full, c("input_id", "gene", "tissue", "group", "expression", "detected_fraction"))
  top <- genExpr(ids, atlas = "fetal", tissue = "heart", output = "top")
  expect_identical(top$group, c("Myeloid cells", "Stromal cells", "Stromal cells"))
  expect_equal(top$detected_fraction, c(0.6, 0.01, 0.25))
  all_organs <- genExpr("A", atlas = "fetal", output = "top")
  expect_equal(subset(all_organs, rank == 1L)$expression, c(12, 80))
  expect_message(empty <- genExpr("A", atlas = "fetal", tissue = "brain"),
                 "Available fetal organs", fixed = TRUE)
  expect_identical(empty, x[FALSE, ])
})

test_that("mouse tumor and immune lookups keep the sample groups and units", {
  tumor <- tempfile()
  immune <- tempfile()
  on.exit(unlink(c(tumor, immune)))
  writeLines(c("GeneID\tgene_short_name\tA-Base-1\tB-Base-1\tA-LEN-1\tA-NT-1",
               "ENSMUSG00000000001\tSpp1\t4\t8\t90\t3"), tumor)
  writeLines(c("GeneSymbol,X#1,X#2,Y#1", "Spp1,2,4,5", "Other,8,6,45"), immune)
  testthat::local_mocked_bindings(exprArchive = function(atlas) {
    switch(atlas, mouse_tumor = tumor, mouse_immune = immune)
  })
  atlases <- c("tumor", "immune")
  expect_message(x <- genExpr("SPP1", atlas = atlases, org = "mouse"),
                 "\\[tumor\\].*\\(TPM\\).*\\[immune\\].*\\(CPM\\)")
  expect_identical(class(x), "data.frame")
  expect_named(x, c("gene", "atlas", "group", "sample_type", "expression"))
  expect_true(all(genExpr("Spp1", atlas = atlases, org = "mouse",
                           output = "sources")$organism == "mouse"))
  top <- genExpr("SPP1", atlas = atlases, org = "mouse", output = "top")
  expect_equal(subset(top, atlas == "tumor")$expression, c(8, 4))
  expect_equal(subset(x, sample_type == "Day 8 lenvatinib")$expression, 90)
  expect_equal(subset(x, atlas == "immune" & group == "X")$expression, 300000)
  full <- genExpr("SPP1", atlas = atlases, org = "mouse", output = "full")
  expect_named(full, c("input_id", names(x), "q25", "q75", "n"))
  expect_identical(subset(full, atlas == "immune" & group == "X")$n, 2L)
  expect_identical(genExpr("ENSMUSG00000000001.3", "tumor", org = "mouse",
                            output = "status")$status, "available")
  selected <- genExpr("Spp1", "tumor", study = "a", org = "mouse")
  expect_identical(selected$group, rep("A", 3L))
  expect_message(genExpr("Spp1", "tumor", study = "missing", org = "mouse"),
                 "listStudies(source = 'mouse_tumor')", fixed = TRUE)
  models <- listStudies(source = "mouse_tumor")
  expect_equal(models$study, c("A", "B"))
  expect_identical(listStudies("a", source = "mouse_tumor")$study, "A")
  expect_equal(genExpr("Spp1", "tumor", study = models$study, org = "mouse"),
               genExpr("Spp1", "tumor", org = "mouse"))
  expect_identical(genExpr("Spp1", org = "mouse", output = "status")$atlas, "immune")
  expect_error(genExpr("Spp1", "tcga", org = "mouse"))
})

test_that("Allen developmental summaries preserve brain structure IDs and age", {
  testthat::local_mocked_bindings(exprAllenQuery = function(criteria) {
    if (startsWith(criteria, "model::SectionDataSet")) {
      age <- data.frame(name = c("P4", "E18.5"), days = c(4, 18.5), embryonic = c(FALSE, TRUE))
      return(list(id = c(1L, 2L), genes = rep(list(data.frame(acronym = "Mbp", entrez_id = 17196)), 2),
                  reference_space = list(age = age)))
    }
    list(section_data_set_id = c(1L, 2L, 2L), structure_id = c(101L, 101L, 102L),
         structure = data.frame(name = rep("Region", 3), acronym = c("A", "A", "B")),
         expression_energy = c(6, 4, 8))
  })
  x <- genExpr("Mbp", atlas = "dev", org = "mouse")
  expect_identical(x$stage, c("E18.5", "E18.5", "P4"))
  expect_identical(x$region_id, c(101L, 102L, 101L))
  expect_equal(x$expression, c(4, 8, 6))
  full <- genExpr("Mbp", atlas = "dev", org = "mouse", output = "full")
  expect_named(full, c("gene", "group", "stage", "region_id", "region_acronym",
                       "age_days", "expression", "q25", "q75", "n"))
  expect_identical(full$stage, x$stage)
})
