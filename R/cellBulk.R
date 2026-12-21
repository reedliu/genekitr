#' Sum single-cell counts by sample and cell type
#'
#' Prepare pseudobulk counts for sample-level differential expression.
#' @param x A Seurat object, a SingleCellExperiment, or a gene-by-cell
#'   matrix of raw counts with named rows and columns.
#' @param sample,cell Metadata columns identifying the biological sample and
#'   the cell type. When omitted, common column names such as
#'   `sample_id` and `cell_type` are recognized.
#' @param condition,donor Optional condition and biological donor columns.
#'   When the sample or cell column is inferred, common names such as
#'   `condition` and `donor_id` are also recognized. Name the donor column
#'   if a donor contributes more than one sample. Explicit `NULL` disables
#'   detection for that field.
#' @param min_cells Minimum cells per sample and cell type for \code{cellDE()}.
#'   Smaller groups remain in the output with \code{included = FALSE}.
#' @param assay For Seurat, use \code{"RNA"} by default. For
#'   SingleCellExperiment, this is the name of the counts assay.
#' @param meta For matrix input, a data frame with cell IDs as row names.
#' @param adjust Optional sample metadata columns to keep for \code{cellDE()}.
#'   Each column must have one value per sample.
#'
#' @return A list with \code{counts}, a gene-by-pseudobulk sparse count matrix,
#'   and \code{samples}, a table in the same column order. The table records
#'   sample, donor, cell type, condition, number of cells, library size and
#'   inclusion. \code{replicates} counts the distinct eligible donors by cell
#'   type and condition. \code{columns} records the metadata columns used.
#'   The sample ID supplies the donor ID when a donor column is unavailable.
#' @details Counts must be finite, nonnegative integers in a dense or sparse
#'   matrix. A sample has one donor and one condition. Split Seurat v5 counts
#'   are joined for aggregation when their cell IDs are distinct.
#' @seealso \code{\link{cellDE}()}, \code{\link{cellEnrich}()} \cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#cellbulk}{Online function guide}
#' @export
cellBulk <- function(x, sample = NULL, cell = NULL, condition = NULL, donor = NULL,
                     min_cells = 1L, assay = NULL, meta = NULL, adjust = NULL) {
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
  infer_metadata <- is.null(sample) || is.null(cell)
  sample <- sample %||% cellBulkGuess(meta, "sample", c("sampleid", "sample", "specimenid"))
  cell <- cell %||% cellBulkGuess(meta, "cell", c("celltype", "celltypeid"),
                                fallback = c("clusterid", "cluster", "seuratclusters"))
  if (infer_metadata && missing(condition)) {
    condition <- cellBulkGuess(meta, "condition", c("condition", "groupid", "treatment", "stim"),
                               required = FALSE)
  }
  if (infer_metadata && missing(donor)) {
    donor <- cellBulkGuess(meta, "donor",
                           c("donorid", "donor", "patientid", "subjectid", "animalid"),
                           required = FALSE)
  }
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
  result <- list(counts = counts, samples = samples, replicates = replicates,
                 columns = list(sample = sample, cell = cell, condition = condition, donor = donor))
  if (length(adjust)) {
    cellDECheckAdjust(adjust, names(meta), "cell metadata")
    covariates <- meta[adjust]
    for (column in adjust) {
      value <- covariates[[column]]
      if (is.null(dim(value)) && (is.character(value) || is.factor(value))) {
        value <- trimws(as.character(value))
        value[value %in% ""] <- NA_character_
      } else if (is.null(dim(value)) && is.numeric(value) && !is.object(value)) {
        value[!is.finite(value)] <- NA_real_
      } else {
        stop("Covariate '", column, "' must be numeric, character or a factor.", call. = FALSE)
      }
      unique_values <- unique(data.frame(sample = group$sample, value = value))
      if (anyDuplicated(unique_values$sample)) {
        stop("Covariate '", column, "' must have one value per sample.", call. = FALSE)
      }
      covariates[[column]] <- value
    }
    result$covariates <- covariates[match(samples$sample, group$sample), , drop = FALSE]
    rownames(result$covariates) <- samples$bulk_id
  }
  structure(result, class = "genekitr_cell_bulk")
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
        layer_cells <- SeuratObject::Cells(source, layer = layers, simplify = FALSE)
        if (anyDuplicated(unlist(layer_cells, use.names = FALSE))) {
          stop("Seurat count layers contain overlapping cell IDs. Select an assay with one raw count per cell.",
               call. = FALSE)
        }
        source <- SeuratObject::JoinLayers(source, layers = "^counts($|\\.)", new = "counts")
        layers <- "counts"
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
    stop("Set '", arg, "' to a metadata column. Available columns: ",
         paste(names(meta), collapse = ", "), ".", call. = FALSE)
  }
  value <- trimws(as.character(meta[[column]]))
  if (anyNA(value) || any(!nzchar(value))) {
    stop("Missing or blank values in metadata column '", column, "'.", call. = FALSE)
  }
  value
}

cellBulkGuess <- function(meta, arg, candidates, fallback = character(), required = TRUE) {
  keys <- tolower(gsub("[^[:alnum:]]", "", names(meta)))
  matches <- names(meta)[keys %in% candidates]
  if (!length(matches)) matches <- names(meta)[keys %in% fallback]
  if (!length(matches)) {
    if (!required) return(NULL)
    stop("Set '", arg, "' to a metadata column. Available columns: ",
         paste(names(meta), collapse = ", "), ".", call. = FALSE)
  }
  if (length(matches) > 1L) {
    values <- lapply(matches, function(x) trimws(as.character(meta[[x]])))
    same <- vapply(values, identical, logical(1L), values[[1L]])
    if (!all(same)) {
      stop("Choose the '", arg, "' column from: ", paste(matches, collapse = ", "), ".",
           call. = FALSE)
    }
  }
  matches[1L]
}
