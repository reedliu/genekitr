#' Sum single-cell counts by sample and cell type
#'
#' Prepare pseudobulk counts for sample-level differential expression.
#' @param x A Seurat object, a SingleCellExperiment, or a gene-by-cell
#'   matrix of raw counts with named rows and columns.
#' @param sample,cell Metadata columns identifying the biological sample and
#'   the cell type.
#' @param condition,donor Optional condition and biological donor columns.
#'   Supply \code{donor} if a donor contributes more than one sample.
#' @param min_cells Minimum cells per sample and cell type for \code{cellDE()}.
#'   Smaller groups remain in the output with \code{included = FALSE}.
#' @param assay For Seurat, use \code{"RNA"} by default. For
#'   SingleCellExperiment, this is the name of the counts assay.
#' @param meta For matrix input, a data frame with cell IDs as row names.
#'
#' @return A list with \code{counts}, a gene-by-pseudobulk sparse count matrix,
#'   and \code{samples}, a table in the same column order. The table records
#'   sample, donor, cell type, condition, number of cells, library size and
#'   inclusion. \code{replicates} counts the distinct eligible donors by cell
#'   type and condition. When omitted, the donor ID is the sample ID.
#' @details Counts must be finite, nonnegative integers in a dense or sparse
#'   matrix. A sample has one donor and one condition. For split Seurat v5 count layers, run
#'   \code{SeuratObject::JoinLayers()} on the selected assay first.
#' @seealso \code{\link{cellDE}()}, \code{\link{cellEnrich}()} \cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#cellbulk}{Online function guide}
#' @export
cellBulk <- function(x, sample, cell, condition = NULL, donor = NULL,
                     min_cells = 1L, assay = NULL, meta = NULL) {
  input <- cellBulkInput(x, assay, meta)
  if (!is.numeric(min_cells) || length(min_cells) != 1L || !is.finite(min_cells) ||
      min_cells < 1 || min_cells != floor(min_cells)) {
    stop("'min_cells' must be a positive integer.", call. = FALSE)
  }
  counts <- input$counts
  ids <- colnames(counts)
  genes <- rownames(counts)
  if (!nrow(counts) || !ncol(counts) || is.null(ids) || is.null(genes) ||
      anyNA(ids) || anyNA(genes) || any(!nzchar(ids)) || any(!nzchar(genes)) ||
      anyDuplicated(ids) || anyDuplicated(genes)) {
    stop("Use a nonempty count matrix with unique gene and cell IDs.", call. = FALSE)
  }
  meta <- input$meta
  if (!is.data.frame(meta) || anyDuplicated(names(meta)) || !all(ids %in% rownames(meta))) {
    stop("Metadata row names must contain every cell ID in the count matrix.", call. = FALSE)
  }
  meta <- meta[ids, , drop = FALSE]
  group <- data.frame(sample = cellBulkColumn(meta, sample, "sample"),
                      cell_type = cellBulkColumn(meta, cell, "cell"),
                      donor = cellBulkColumn(meta, donor %||% sample, "donor"),
                      condition = if (is.null(condition)) rep(NA_character_, length(ids)) else
                        cellBulkColumn(meta, condition, "condition"))
  if (anyDuplicated(unique(group[c("sample", "donor", "condition")])$sample)) {
    stop("A sample has multiple donors or conditions. Supply a unique sample ID for each specimen.",
         call. = FALSE)
  }

  if (inherits(counts, "sparseMatrix")) {
    values <- if ("x" %in% methods::slotNames(counts)) methods::slot(counts, "x") else NULL
  } else {
    values <- counts
  }
  if (!is.numeric(values) || is.complex(values) || any(!is.finite(values)) ||
      any(values < 0 | values != floor(values))) {
    stop("Use finite, nonnegative integer counts from the raw counts assay.", call. = FALSE)
  }
  keys <- dplyr::group_by(group, .data$sample, .data$cell_type)
  index <- dplyr::group_indices(keys)
  samples <- group[match(seq_len(max(index)), index), , drop = FALSE]
  samples$bulk_id <- paste0("bulk", seq_len(nrow(samples)))
  membership <- Matrix::sparseMatrix(i = seq_along(index), j = index, x = 1,
    dims = c(length(index), nrow(samples)), dimnames = list(ids, samples$bulk_id))
  if (is.matrix(counts)) counts <- Matrix::Matrix(counts, sparse = TRUE)
  counts <- counts %*% membership
  samples$cells <- tabulate(index, nrow(samples))
  samples$library_size <- as.numeric(Matrix::colSums(counts))
  samples$included <- samples$cells >= min_cells & samples$library_size > 0
  samples$status <- ifelse(samples$library_size == 0, "zero_library",
                           ifelse(samples$included, "included", "too_few_cells"))
  samples <- samples[c("bulk_id", "sample", "cell_type", "donor", "condition",
                       "cells", "library_size", "included", "status")]
  rownames(samples) <- NULL
  replicates <- dplyr::summarise(samples,
    samples = sum(.data$included), donors = dplyr::n_distinct(.data$donor[.data$included]),
    .by = c("cell_type", "condition"))
  structure(list(counts = counts, samples = samples, replicates = replicates),
            class = "genekitr_cell_bulk")
}

cellBulkInput <- function(x, assay, meta) {
  if (inherits(x, "Seurat")) {
    if (!requireNamespace("SeuratObject", quietly = TRUE)) {
      stop("Install 'SeuratObject' to read Seurat counts.", call. = FALSE)
    }
    assay <- assay %||% "RNA"
    source <- x[[assay]]
    if (is.null(source)) stop("The Seurat object has no '", assay, "' assay.", call. = FALSE)
    if (utils::packageVersion("SeuratObject") >= "5.0.0") {
      layers <- grep("^counts($|\\.)", SeuratObject::Layers(source), value = TRUE)
      if (length(layers) > 1L) {
        stop("Supply one Seurat 'counts' layer. Join split layers with SeuratObject::JoinLayers().",
             call. = FALSE)
      }
      if (!length(layers)) stop("The Seurat assay has no raw counts layer.", call. = FALSE)
      counts <- SeuratObject::LayerData(source, layer = layers)
    } else {
      counts <- SeuratObject::GetAssayData(source, slot = "counts")
    }
    meta <- x[[]]
  } else if (inherits(x, "SingleCellExperiment")) {
    if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
      stop("Install 'SingleCellExperiment' to read SingleCellExperiment counts.", call. = FALSE)
    }
    counts <- SummarizedExperiment::assay(x, assay %||% "counts")
    meta <- as.data.frame(SummarizedExperiment::colData(x))
  } else {
    counts <- x
  }
  if (!is.matrix(counts) && !inherits(counts, "sparseMatrix")) {
    stop("Supply a Seurat object, a SingleCellExperiment or a dense or sparse count matrix.",
         call. = FALSE)
  }
  list(counts = counts, meta = meta)
}

cellBulkColumn <- function(meta, column, arg) {
  if (!is.character(column) || length(column) != 1L || is.na(column) ||
      !column %in% names(meta) || !is.atomic(meta[[column]]) || !is.null(dim(meta[[column]]))) {
    stop("Set '", arg, "' to the name of a metadata column.", call. = FALSE)
  }
  value <- trimws(as.character(meta[[column]]))
  if (anyNA(value) || any(!nzchar(value))) {
    stop("Missing or blank values in metadata column '", column, "'.", call. = FALSE)
  }
  value
}
