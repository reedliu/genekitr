cellBulkFixture <- function() {
  set.seed(518)
  specimens <- data.frame(
    sample = c("a1", "a2", "a3", "b1", "b2", "b3", "b4"),
    donor = c("D1", "D1", "D2", "D1", "D2", "D3", "D3"),
    treatment = rep(c("control", "treated"), c(3, 4))
  )
  meta <- specimens[rep(seq_len(nrow(specimens)), each = 4), ]
  meta$cell <- rep(c("T", "T", "T", "Rare"), nrow(specimens))
  rownames(meta) <- paste0("cell", seq_len(nrow(meta)))
  counts <- matrix(stats::rnbinom(80 * nrow(meta), mu = 15, size = 4), nrow = 80,
                   dimnames = list(paste0("Gene", 1:80), rownames(meta)))
  counts[1:8, meta$treatment == "treated"] <- counts[1:8, meta$treatment == "treated"] * 4
  counts[80, ] <- 0
  list(counts = counts, meta = meta)
}

test_that("cellBulk aligns metadata and audits excluded libraries", {
  x <- cellBulkFixture()
  dense <- cellBulk(x$counts, "sample", "cell", "treatment", "donor", min_cells = 2,
                    meta = x$meta[nrow(x$meta):1, ])
  sparse <- cellBulk(Matrix::Matrix(x$counts, sparse = TRUE), "sample", "cell",
                     "treatment", "donor", min_cells = 2, meta = x$meta)
  expect_equal(dense, sparse)
  expect_identical(dense$samples$bulk_id, colnames(dense$counts))
  expect_true(all(dense$samples$status[dense$samples$cell_type == "Rare"] == "too_few_cells"))
  expect_equal(dense$replicates$donors[dense$replicates$cell_type == "T"], c(2, 3))
  first <- dense$samples[1, ]
  selected <- x$meta$sample == first$sample & x$meta$cell == first$cell_type
  expect_equal(dense$counts[, first$bulk_id], rowSums(x$counts[, selected, drop = FALSE]))
  expect_error(cellBulk(x$counts, "sample", "cell", meta = x$meta[-1, ]), "every cell ID")
  x$counts[1, 1] <- 1.5
  expect_error(cellBulk(x$counts, "sample", "cell", meta = x$meta), "raw counts")
})

test_that("Seurat and SingleCellExperiment adapters reproduce matrix aggregation", {
  skip_if_not_installed("SeuratObject")
  skip_if_not_installed("SingleCellExperiment")
  x <- cellBulkFixture()
  sparse <- Matrix::Matrix(x$counts, sparse = TRUE)
  expected <- cellBulk(sparse, "sample", "cell", meta = x$meta)
  sce <- SingleCellExperiment::SingleCellExperiment(list(counts = sparse), colData = x$meta)
  seu <- SeuratObject::CreateSeuratObject(sparse, meta.data = x$meta)
  expect_equal(cellBulk(sce, "sample", "cell"), expected)
  expect_equal(cellBulk(seu, "sample", "cell"), expected)
  if (utils::packageVersion("SeuratObject") >= "5.0.0") {
    seu[["legacy"]] <- SeuratObject::CreateAssayObject(counts = sparse)
    expect_equal(cellBulk(seu, "sample", "cell", assay = "legacy"), expected)
    seu[["RNA"]] <- split(seu[["RNA"]], f = x$meta$treatment)
    expect_equal(cellBulk(seu, "sample", "cell"), expected)
    expect_length(SeuratObject::Layers(seu[["RNA"]]), 2L)
    seu <- SeuratObject::JoinLayers(seu, assay = "RNA")
    expect_equal(cellBulk(seu, "sample", "cell"), expected)
  }
})

test_that("cellDE keeps complete pairs and preserves skipped cell types", {
  skip_if_not_installed("edgeR")
  x <- cellBulkFixture()
  bulk <- cellBulk(x$counts, "sample", "cell", "treatment", "donor", min_cells = 2, meta = x$meta)
  orders <- c("control", "treated")
  de <- suppressMessages(cellDE(bulk, orders, paired = TRUE))
  coverage <- attr(de, "coverage")
  expect_identical(coverage$status, c("too_few_pairs", "tested"))
  expect_equal(coverage$paired_donors, c(0, 2))
  expect_equal(sum(attr(de, "samples")$used), 5L)
  expect_true(all(de$log2fc[de$gene_id %in% paste0("Gene", 1:8)] > 0))
  expect_false("Gene80" %in% de$gene_id)
  expect_equal(de$p_adjust, p.adjust(de$p_value, "BH"))
  expect_equal(plotVolcano(de)$data$stat, de$p_adjust)

  inverse <- suppressMessages(cellDE(bulk, rev(orders), paired = TRUE))
  expect_equal(inverse$log2fc, -de$log2fc, tolerance = 1e-7)
  expect_equal(inverse$p_value, de$p_value, tolerance = 1e-7)
  expect_error(cellDE(bulk, orders), "Set paired = TRUE")
  unpaired <- suppressMessages(cellDE(bulk, orders, paired = FALSE))
  expect_equal(nrow(unpaired), 0)
  expect_identical(attr(unpaired, "coverage")$status, c("too_few_donors", "overlapping_donors"))
  x$meta$donor <- paste(x$meta$treatment, x$meta$donor)
  independent <- cellBulk(x$counts, "sample", "cell", "treatment", "donor",
                          min_cells = 2, meta = x$meta)
  independent_de <- suppressMessages(cellDE(independent, orders))
  expect_equal(sum(attr(independent_de, "samples")$used), 7L)
  expect_true(all(independent_de$log2fc[independent_de$gene_id %in% paste0("Gene", 1:8)] > 0))
  sets <- data.frame(term = rep("Signal", 8), gene = paste0("Gene", 1:8))
  expect_error(cellEnrich(unpaired, sets, scope = "all_tested"), "No cell type")
  fit <- cellEnrich(de, sets, scope = "all_tested", min_gset_size = 1)
  expect_identical(cellEnrich(de, sets, min_gset_size = 1), fit)
  expect_error(cellEnrich(unpaired, sets), "No cell type")
  expect_error(cellEnrich(de[-1L, ], sets), "complete cellDE")
  expect_error(cellEnrich(de[c(2L, 2:nrow(de)), ], sets), "complete cellDE")
  expect_error(cellEnrich(transform(de, other_id = gene_id), sets, gene_col = "other_id"),
               "complete external DE")
  expect_error(cellEnrich(de, sets, scope = "unknown"), "complete cellDE")
  expect_identical(prepareGSEA(de), prepareGSEA(de, "stat"))
  expect_identical(fit$metadata$cell_enrichment$de_coverage, coverage)
  context <- genContext(fit, "Gene1")
  expect_identical(context$coverage$status, c("observed", "too_few_pairs"))
})

test_that("cellDE compares methods on the same donor libraries and keeps the edgeR statistics", {
  skip_if_not_installed("edgeR")
  skip_if_not_installed("limma")
  skip_if_not_installed("DESeq2")
  x <- cellBulkFixture()
  bulk <- cellBulk(x$counts, "sample", "cell", "treatment", "donor", min_cells = 2, meta = x$meta)
  contrast <- c("control", "treated")
  edge <- suppressMessages(cellDE(bulk, contrast, paired = TRUE))
  compare <- suppressMessages(cellDE(bulk, contrast, paired = TRUE, compare = TRUE))
  detail <- attr(compare, "methods")
  expect_identical(compare$gene_id, edge$gene_id[order(edge$p_value, edge$gene_id)])
  expect_equal(compare$stat, edge$stat[match(compare$gene_id, edge$gene_id)])
  expect_identical(attr(compare, "samples"), attr(edge, "samples"))
  expect_identical(attr(compare, "coverage"), attr(edge, "coverage"))
  expect_equal(nrow(attr(compare, "method_issues")), 0L)
  expect_equal(nrow(detail), 3L * nrow(edge))
  expect_true(all(compare$reference_detected == 2 & compare$comparison_detected == 2))
  leading <- subset(detail, gene_id %in% paste0("Gene", 1:8))
  expect_true(all(leading$log2fc > 0))
  expect_true(all(compare$agreement[compare$gene_id %in% leading$gene_id] == "same_direction"))
  for (rows in split(detail, detail$method)) {
    expect_equal(rows$p_adjust, p.adjust(rows$p_value, "BH"))
  }
  sets <- data.frame(term = rep("Signal", 8L), gene = paste0("Gene", 1:8))
  fit <- cellEnrich(compare, sets, scope = "all_tested", min_gset_size = 1L)
  expect_identical(genContext(fit, "Gene1")$coverage$status, c("observed", "too_few_pairs"))
  empty <- suppressMessages(cellDE(bulk, contrast, paired = FALSE, compare = TRUE))
  expect_equal(nrow(empty), 0L)
  expect_identical(names(empty), names(compare))
  expect_identical(names(attr(empty, "methods")), names(detail))
})

test_that("cellDE uses standard metadata and announces the inferred comparison", {
  skip_if_not_installed("edgeR")
  x <- cellBulkFixture()
  meta <- x$meta[x$meta$donor != "D3", ]
  counts <- x$counts[, rownames(meta), drop = FALSE]
  names(meta) <- c("Sample_ID", "donor_id", "condition", "cell_type")
  meta$condition[meta$condition == "control"] <- "Vehicle"
  meta$condition[meta$condition == "treated"] <- "Drug"
  explicit <- cellBulk(counts, "Sample_ID", "cell_type", "condition", "donor_id",
                       min_cells = 2, meta = meta)
  expected <- suppressMessages(cellDE(explicit, c("Vehicle", "Drug"), paired = TRUE))
  expect_message(actual <- cellDE(counts, meta = meta, min_cells = 2),
                 "Drug vs Vehicle.*paired donors")
  expect_identical(actual, expected)
  expect_identical(attr(actual, "columns")$sample, "Sample_ID")
  expect_true(attr(actual, "paired"))

  conflict <- meta
  conflict$treatment <- "unknown"
  expect_error(cellDE(counts, meta = conflict), "Choose the 'condition' column")
  expect_error(cellDE(counts, meta = meta, contrast = c("Drgu", "Vehicle")),
               'Conditions: "Vehicle", "Drug"')
  ambiguous <- meta
  ambiguous$condition[ambiguous$condition == "Vehicle"] <- "T1"
  expect_error(cellDE(counts, meta = ambiguous), "Set contrast")

  missing_sample <- meta[names(meta) != "Sample_ID"]
  missing_sample$orig.ident <- "whole_project"
  expect_error(cellDE(counts, meta = missing_sample), "Set 'sample'.*orig.ident")
})

test_that("cellDE reports absorbed, missing and confounded covariates", {
  skip_if_not_installed("edgeR")
  x <- cellBulkFixture()
  x$meta$age <- match(x$meta$donor, c("D1", "D2", "D3")) + 40
  x$meta$batch <- x$meta$treatment
  run <- function(adjust) cellDE(x$counts, paired = TRUE, sample = "sample", cell = "cell",
                                condition = "treatment", donor = "donor", meta = x$meta,
                                min_cells = 2, adjust = adjust)
  expect_error(run("absent"), "Covariates missing from cell metadata")
  basic <- suppressMessages(run(NULL))
  adjusted <- suppressMessages(run("age"))
  expect_equal(adjusted$log2fc, basic$log2fc)
  expect_identical(attr(adjusted, "design")$T$status, "absorbed_by_donor")
  confounded <- suppressMessages(run("batch"))
  expect_identical(attr(confounded, "coverage")$status, c("too_few_pairs", "confounded_design"))
  expect_equal(nrow(confounded), 0L)
  x$meta$age[x$meta$sample == "b2"] <- NA
  missing <- suppressMessages(run("age"))
  expect_identical(attr(missing, "coverage")$status, rep("too_few_pairs", 2))
  expect_equal(sum(attr(missing, "samples")$missing_covariate), 2L)
  x$meta$batch[x$meta$sample == "a2"] <- "other batch"
  conflicting <- suppressMessages(run("batch"))
  expect_identical(attr(conflicting, "coverage")$status[2], "conflicting_covariates")
  x$meta$batch[1] <- "different within sample"
  expect_error(run("batch"), "must have one value per sample")
})

test_that("cellDE tests a paired cell-type interaction and audits the matching", {
  skip_if_not_installed("edgeR")
  skip_if_not_installed("limma")
  x <- cellBulkFixture()
  affected <- x$meta$treatment == "treated" & x$meta$cell == "T"
  x$counts[1:8, affected] <- x$counts[1:8, affected] * 5
  bulk <- cellBulk(x$counts, "sample", "cell", "treatment", "donor", meta = x$meta)
  cells <- c("Rare", "T")
  expect_error(cellDE(bulk, paired = TRUE, cells = c("Typo", "T")), "Cell types:")
  expect_error(cellDE(bulk, paired = TRUE, compare = TRUE, cells = cells), "compare = FALSE")
  x <- cellDE(bulk, paired = TRUE, cells = cells)
  y <- cellDE(bulk, paired = TRUE, cells = rev(cells))
  expect_identical(attr(x, "coverage")$paired_donors, 2L)
  expect_equal(sum(attr(x, "samples")$used), 10L)
  expect_true(all(x$log2fc[x$gene_id %in% paste0("Gene", 1:8)] > 0))
  expect_equal(x$log2fc, -y$log2fc, tolerance = 1e-10)
  expect_equal(x$p_value, y$p_value, tolerance = 1e-10)
  expect_equal(x$ci_low, -y$ci_high, tolerance = 1e-10)
  expect_equal(x$p_adjust, p.adjust(x$p_value, "BH"))
  expect_equal(plotVolcano(x)$data$stat, x$p_adjust)
  mask <- bulk$samples$sample == "a3" & bulk$samples$cell_type == "Rare"
  bulk$samples$included[mask] <- FALSE
  expect_message(skipped <- cellDE(bulk, paired = TRUE, cells = cells), "skipped")
  coverage <- attr(skipped, "coverage")
  expect_equal(coverage$paired_donors, 1L)
  expect_identical(coverage$status, "too_few_pairs")
  expect_equal(nrow(skipped), 0L)
  expect_false(any(attr(skipped, "samples")$used))
})
