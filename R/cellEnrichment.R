#' Trace enrichment to genes in each group
#'
#' Run ORA or GSEA on a grouped differential expression table and trace each
#' contributing gene back to its input row.
#' @param de Complete differential expression table with one group label per
#'   cell type and contrast. Each row represents a gene tested in that group.
#' @param geneset Term-to-gene table, or a collection with the table in
#'   \code{$geneset}. Its gene IDs must use the same namespace as the mapped IDs.
#' @param scope Use \code{"all_tested"} to declare that \code{de} includes
#'   genes tested above and below the significance cutoff. You can omit this
#'   for complete \code{cellDE()} output with the original gene and group columns and
#'   matching coverage counts. Filtered marker lists and tables of unknown
#'   scope cannot supply the analysis background.
#' @param method Use \code{"ORA"} for over-representation analysis or
#'   \code{"GSEA"} for enrichment of a signed ranking.
#' @param gene_col,group_col Names of the gene ID and group columns.
#' @param effect_col,p_adjust_col Names of the signed effect and adjusted P
#'   value columns for ORA.
#' @param score_col Name of the signed ranking statistic column for GSEA.
#' @param eligible_col Optional logical column marking rows eligible for selection.
#' @param id_reference Optional single-species annotation snapshot for
#'   \code{auditId()}. Its \code{gene_id} must match the gene-set namespace.
#'   With \code{NULL}, input IDs are taken as supplied after trimming whitespace.
#' @param id_metadata Optional named list of \code{source}, \code{release},
#'   \code{organism} and \code{genome_build} labels for the input IDs.
#' @param p_cutoff,effect_cutoff,direction Foreground settings for \code{prepareORA()}.
#' @param ... Arguments passed to \code{compareORA()} or \code{compareGSEA()},
#'   such as \code{min_gset_size} and \code{reference}.
#'
#' @return A list. Start with \code{results} for pathway statistics by group.
#'   \code{drivers} identifies ORA contributors or GSEA leading-edge genes and links
#'   them to the original statistics. \code{row_audit} explains mapping, selection and
#'   exclusions. Pass the fit to \code{genContext()} to inspect a single gene.
#' @details The caller declares input completeness. When a reference is supplied,
#'   strict ID mapping excludes unresolved inputs. All rows that resolve to the
#'   same gene within a group are excluded and flagged as \code{duplicate_gene}.
#'   A gene may be retained independently in multiple groups. Between-group
#'   differences in enrichment calls and drivers are descriptive. Claims of
#'   cell-type specificity require a direct contrast with sample-level replication.
#'   For input from \code{cellDE()}, \code{metadata$cell_enrichment$de_coverage}
#'   retains the reasons why cell types were skipped.
#' @seealso \code{genContext()}, \code{auditId()}, \code{compareORA()},
#'   \code{compareGSEA()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#cellenrich}{Online function guide}
#' @export
#' @examples
#' de <- data.frame(gene_id = c("A", "B", "A", "B"),
#'                  group = rep(c("NK", "T"), each = 2),
#'                  log2fc = c(1.2, 0.1, 0.3, 1.4),
#'                  p_adjust = c(0.01, 0.8, 0.6, 0.02))
#' gs <- data.frame(term = c("T1", "T2"), gene = c("A", "B"))
#' x <- cellEnrich(de, gs, scope = "all_tested", min_gset_size = 1)
#' x$drivers
#' genContext(x, "A")
cellEnrich <- function(de, geneset, scope = "unknown", method = c("ORA", "GSEA"),
                           gene_col = "gene_id", group_col = "group",
                           effect_col = "log2fc", p_adjust_col = "p_adjust",
                           score_col = "stat", eligible_col = NULL,
                           id_reference = NULL, id_metadata = list(),
                           p_cutoff = 0.05, effect_cutoff = 0,
                           direction = c("both", "up", "down"), ...) {
  method <- match.arg(method)
  de_coverage <- if (identical(group_col, "group")) attr(de, "coverage", exact = TRUE)
  if (missing(scope) && identical(gene_col, "gene_id") && completeCellDE(de, de_coverage)) {
    scope <- "all_tested"
  }
  if (!identical(scope, "all_tested")) {
    stop("Supply the complete cellDE() result. For a complete external DE table, set scope = 'all_tested'.",
         call. = FALSE)
  }
  if (!is.null(de_coverage) && !nrow(de)) {
    stop("No cell type has tested genes. Check attr(de, 'coverage').", call. = FALSE)
  }
  columns <- c(list(gene_col, group_col),
               if (method == "ORA") list(effect_col, p_adjust_col) else list(score_col))
  de_input <- readEnrichmentColumns(de, columns, eligible_col)
  mapping <- auditCellIds(de_input$gene, id_reference, id_metadata)
  mapped <- mapping$mapping
  group <- de_input$group
  resolved <- which(!is.na(mapped$gene_id))
  pairs <- data.frame(group = group[resolved], gene_id = mapped$gene_id[resolved])
  duplicates <- resolved[duplicated(pairs) | duplicated(pairs, fromLast = TRUE)]
  analysis_de <- data.frame(gene_id = mapped$gene_id, group = group,
                            eligible = de_input$eligible)
  analysis_de$gene_id[duplicates] <- NA_character_

  if (method == "ORA") {
    analysis_de$log2fc <- de[[effect_col]]
    analysis_de$p_adjust <- de[[p_adjust_col]]
    prepared <- prepareORA(analysis_de, eligible_col = "eligible", p_cutoff = p_cutoff,
                           effect_cutoff = effect_cutoff, direction = match.arg(direction))
    fit <- compareORA(prepared$gene_lists, prepared$universe, geneset, ...)
    effective <- fit$background
    drivers <- fit$contributors
    preparation <- prepared$settings[c("p_cutoff", "effect_cutoff", "direction")]
  } else {
    analysis_de$stat <- de[[score_col]]
    prepared <- prepareGSEA(analysis_de, "stat", eligible_col = "eligible",
                            ranked_scope = scope)
    fit <- compareGSEA(prepared, geneset, ...)
    effective <- lapply(prepared$rankings, names)
    drivers <- fit$leading_edge
    preparation <- list()
  }

  row_audit <- prepared$audit
  row_audit$gene_id <- mapped$gene_id
  row_audit$input_id <- mapped$input_id
  row_audit$mapping_status <- mapped$status
  row_audit$eligible <- de_input$eligible
  row_audit$status[is.na(mapped$gene_id)] <- mapped$status[is.na(mapped$gene_id)]
  row_audit$status[duplicates] <- "duplicate_gene"
  for (column in c(effect_col, "p_value", p_adjust_col)) {
    if (is.numeric(de[[column]]) && is.null(dim(de[[column]]))) {
      if (identical(column, effect_col)) row_audit$log2fc <- de[[column]]
      if (identical(column, "p_value")) row_audit$p_value <- de[[column]]
      if (identical(column, p_adjust_col)) row_audit$p_adjust <- de[[column]]
    }
  }
  row_audit$in_effective_background <- FALSE
  driver_rows <- integer(nrow(drivers))
  rows <- split(seq_len(nrow(row_audit)), group)
  driver_groups <- split(seq_len(nrow(drivers)), drivers$group)
  for (name in names(rows)) {
    i <- rows[[name]]
    included <- i[analysis_de$gene_id[i] %in% effective[[name]]]
    row_audit$in_effective_background[included] <- TRUE
    j <- driver_groups[[name]]
    if (!length(j)) next
    driver_rows[j] <- included[match(drivers$gene_id[j], row_audit$gene_id[included])]
  }
  drivers$input_row_id <- driver_rows
  drivers$input_id <- row_audit$input_id[driver_rows]
  drivers$mapping_status <- row_audit$mapping_status[driver_rows]
  if (method == "ORA") {
    drivers$effect <- row_audit$effect[driver_rows]
    drivers$p_adjust_gene <- row_audit$p_adjust[driver_rows]
  }
  mapping$mapping$group <- group
  fit$mapping <- mapping
  fit$row_audit <- row_audit
  fit$drivers <- drivers
  fit$metadata$cell_enrichment <- list(scope = scope, inference = "descriptive",
                                     input_columns = unlist(columns),
                                     eligible_col = eligible_col,
                                     statistic_columns = list(
                                       score = if (method == "GSEA") score_col,
                                       log2fc = effect_col, p_adjust = p_adjust_col
                                     ),
                                     preparation = preparation,
                                     id_mapping = mapping$metadata)
  fit$metadata$cell_enrichment$de_coverage <- de_coverage
  fit
}

completeCellDE <- function(de, coverage) {
  if (!is.data.frame(de) || !all(c("gene_id", "group") %in% names(de)) ||
      is.null(attr(de, "contrast", exact = TRUE)) ||
      !is.data.frame(coverage) || !nrow(coverage) ||
      !all(c("group", "genes_tested") %in% names(coverage)) ||
      anyNA(coverage$group) || anyDuplicated(coverage$group) ||
      anyNA(de$gene_id) || anyDuplicated(de[c("group", "gene_id")])) {
    return(FALSE)
  }
  group <- match(de$group, coverage$group)
  !anyNA(group) && is.numeric(coverage$genes_tested) && !anyNA(coverage$genes_tested) &&
    all(tabulate(group, nbins = nrow(coverage)) == coverage$genes_tested)
}

auditCellIds <- function(id, reference, metadata) {
  labels <- c("source", "release", "organism", "genome_build")
  is_label <- function(x) is.character(x) && length(x) == 1L
  if (!is.list(metadata) || length(metadata) &&
      (is.null(names(metadata)) || anyDuplicated(names(metadata)) ||
       !all(names(metadata) %in% labels) ||
       !all(vapply(metadata, is_label, logical(1L))))) {
    stop("'id_metadata' must be a named list of scalar annotation labels.", call. = FALSE)
  }
  if (!is.null(reference)) {
    args <- c(list(id = id, reference = reference, policy = "strict"), metadata)
    return(do.call(auditId, args))
  }
  gene_id <- trimws(id)
  gene_id[!nzchar(gene_id)] <- NA_character_
  status <- ifelse(is.na(gene_id), "missing_input", "as_supplied")
  list(mapping = data.frame(input_row_id = seq_along(id), input_id = id,
                            gene_id = gene_id, status = status),
       metadata = c(list(policy = "as_supplied"), metadata))
}

#' @rdname cellEnrich
#' @export
cellEnrichment <- cellEnrich
