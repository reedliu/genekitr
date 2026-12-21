#' Trace a pathway to its genes
#'
#' Check pathway membership, whether a gene entered the analysis, and whether
#' it contributed to the reported result.
#' @param fit Result from \code{cellEnrich()}, \code{compareGSEA()},
#'   \code{compareORA()}, \code{genORA()}, \code{genGSEA()} or \code{importFGSEA()}.
#' @param term_id Exact term ID in the collection. For reported terms, see
#'   \code{fit$results$term_id} in grouped fits, \code{fit$gsea_df$ID} in single
#'   GSEA fits, or \code{fit$ID} in \code{genORA()} tables.
#' @param gene_id Optional gene IDs in the analysis namespace. By default,
#'   return the full membership of the term.
#' @param group Optional group names. The default includes all fitted groups.
#' @return A data frame. \code{in_analysis} indicates membership in the
#'   effective ORA background or GSEA ranking. \code{contributes} identifies
#'   ORA hits or GSEA leading-edge genes. Missing result statistics or an absent
#'   leading edge are recorded as unknown where appropriate. A \code{cellEnrich()}
#'   fit supplies input IDs, row indices, and available gene statistics.
#'   \code{score} is the GSEA ranking statistic. \code{log2fc}, when available,
#'   is the gene effect supplied with the differential expression table.
#'   The \code{provenance} attribute records source and analysis metadata.
#' @seealso \code{gseaPathway()}, \code{genContext()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/enrichment.html#pathwaygenes}{Online function guide}
#' @export
#' @examples
#' de <- data.frame(gene_id = c("A", "B", "C"), group = "RNA",
#'                  log2fc = c(2, -1, 0.5), p_adjust = c(0.01, 0.1, 0.2))
#' sets <- data.frame(term = "T1", gene = c("A", "B"))
#' fit <- cellEnrich(de, sets, scope = "all_tested", min_gset_size = 1)
#' pathwayGenes(fit, "T1", c("A", "C"))
pathwayGenes <- function(fit, term_id, gene_id = NULL, group = NULL) {
  if (!is.character(term_id) || length(term_id) != 1L ||
      is.na(term_id) || !nzchar(term_id)) {
    stop("Supply one pathway ID.", call. = FALSE)
  }
  if (!is.null(gene_id) &&
      (!(is.character(gene_id) || (is.numeric(gene_id) && all(is.finite(gene_id)))) ||
       !is.null(dim(gene_id)) || !length(gene_id) || anyNA(gene_id) ||
       any(!nzchar(trimws(gene_id))))) {
    stop("Supply gene IDs in the analysis namespace.", call. = FALSE)
  }
  native_ora <- attr(fit, "ora_membership", exact = TRUE)
  if (is.data.frame(fit) && is.null(native_ora)) {
    stop("Use a current genORA() result with saved pathway membership, or a grouped fit.", call. = FALSE)
  }
  if (!is.null(native_ora)) {
    return(oraPathwayGenes(fit, native_ora, term_id, gene_id, group))
  }
  if (!is.list(fit)) {
    stop("Supply a supported enrichment result. See ?pathwayGenes.", call. = FALSE)
  }
  single <- is.data.frame(fit$gsea_df) && is.data.frame(fit$genelist)
  gsea <- single || is.data.frame(fit$leading_edge)
  collection <- if (single) fit$geneset else fit$inputs$geneset
  sets <- if (is.data.frame(collection)) collection else collection$geneset
  if (is.data.frame(fit$source_result) && !is.data.frame(fit$genelist)) {
    stop("Supply the original ranks and complete gene sets to importFGSEA() for gene tracing.", call. = FALSE)
  }
  if (!is.data.frame(sets) || ncol(sets) < 2L ||
      (!single && !is.data.frame(fit$results))) {
    stop("Supply a supported result with its gene sets. See ?pathwayGenes.", call. = FALSE)
  }
  members <- unique(as.character(sets[[2L]][which(sets[[1L]] == term_id)]))
  if (!length(members)) {
    reported <- if (single) fit$gsea_df[[1L]] else fit$results$term_id
    guide <- if (single) "fit$gsea_df$ID" else "fit$results$term_id"
    stop("Choose a term ID from the fitted gene sets.", choiceExamples(as.character(reported)),
         " See ", guide, " for result IDs.", call. = FALSE)
  }
  genes <- if (is.null(gene_id)) members else unique(trimws(as.character(gene_id)))
  if (single) {
    rank_vectors <- list(all = stats::setNames(fit$genelist[[2L]], fit$genelist[[1L]]))
    row <- match(term_id, fit$gsea_df[[1L]])
    edges <- if (!is.na(row) && "core_enriched_geneID" %in% names(fit$gsea_df)) {
      strsplit(as.character(fit$gsea_df$core_enriched_geneID[row]), "/", fixed = TRUE)[[1L]]
    }
    tested <- attr(fit, "gsea_statistics", exact = TRUE)
    term_status <- if (!is.na(row)) "reported" else
      if (term_id %in% tested$pathway) "tested_unreported" else "unavailable"
    results <- data.frame(group = "all", status = term_status)
    if (is.data.frame(fit$source_result) && !is.na(row)) {
      edges <- as.character(fit$source_result$leadingEdge[[row]])
    }
    drivers <- data.frame(group = rep("all", length(edges)), gene_id = as.character(edges))
  } else {
    results <- fit$results[which(fit$results$term_id == term_id), , drop = FALSE]
    if (gsea) {
      rank_vectors <- fit$inputs$rankings
      if (inherits(rank_vectors, "genekitr_gsea_inputs")) rank_vectors <- rank_vectors$rankings
    }
    drivers <- if (gsea) fit$leading_edge else fit$contributors
    drivers <- drivers[which(drivers$term_id == term_id), , drop = FALSE]
  }
  groups <- if (is.null(group)) results$group else unique(group)
  if (!is.character(groups) || !length(groups) || anyNA(groups) ||
      !all(groups %in% results$group)) {
    stop("Choose a group from the fitted result: ", paste(results$group, collapse = ", "), call. = FALSE)
  }
  audit <- fit$row_audit
  table <- lapply(groups, function(label) {
    status <- results$status[match(label, results$group)]
    ranks <- if (gsea) rank_vectors[[label]]
    background <- if (gsea) names(ranks) else if (is.list(fit$background)) {
      fit$background[[label]]
    } else fit$background
    in_pathway <- genes %in% members
    in_analysis <- genes %in% background
    edge_known <- if (single) !is.null(edges) && !anyNA(edges) && status == "reported" else identical(status, "tested")
    contributes <- ifelse(!in_pathway | !in_analysis, FALSE,
                          if (edge_known) genes %in% drivers$gene_id[drivers$group == label] else NA)
    rows <- data.frame(group = label, term_id = term_id, gene_id = genes,
                       in_pathway, in_analysis, contributes, term_status = status)
    if (gsea) {
      rows$rank <- match(genes, names(ranks))
      rows$score <- if (length(ranks)) unname(ranks[genes]) else rep(NA_real_, length(genes))
    }
    if (is.data.frame(audit)) {
      input <- audit[which(audit$group == label & audit$gene_id %in% genes), , drop = FALSE]
      fields <- c("gene_id", "input_row_id", "input_id", "mapping_status", "status",
                  "log2fc", "effect", "p_value", "p_adjust")
      fields <- intersect(fields, names(input))
      input <- input[fields]
      names(input)[names(input) == "status"] <- "input_status"
      if (!"log2fc" %in% names(input) && "effect" %in% names(input)) {
        names(input)[names(input) == "effect"] <- "log2fc"
      }
      input$effect <- NULL
      rows <- dplyr::left_join(rows, input, by = "gene_id")
      rows$input_status[is.na(rows$input_status)] <- "absent_from_input"
    } else if (inherits(fit$inputs$rankings, "genekitr_gsea_inputs")) {
      input <- fit$inputs$rankings$audit
      input <- input[which(input$group == label & input$gene_id %in% genes),
                     c("gene_id", "input_row_id", "status"), drop = FALSE]
      names(input)[3L] <- "input_status"
      rows <- dplyr::left_join(rows, input, by = "gene_id")
      rows$input_status[is.na(rows$input_status)] <- "absent_from_input"
    }
    rows
  })
  out <- dplyr::bind_rows(table)
  attr(out, "method") <- if (gsea) "GSEA" else "ORA"
  attr(out, "provenance") <- list(analysis = if (single) attr(fit, "enrichment_provenance") else fit$metadata,
                                  annotation = if (single) attr(fit, "annotation") else attr(collection, "annotation"))
  out
}

oraPathwayGenes <- function(fit, input, term_id, gene_id, group) {
  members <- input$pathways[[term_id]]
  if (!length(members)) {
    stop("Choose a pathway reported by genORA().", choiceExamples(as.character(fit[[1L]])),
         " See the first column for reported terms.", call. = FALSE)
  }
  genes <- if (is.null(gene_id)) members else unique(trimws(as.character(gene_id)))
  groups <- if (is.null(group)) names(input$foregrounds) else unique(group)
  if (!is.character(groups) || !length(groups) || anyNA(groups) ||
      !all(groups %in% names(input$foregrounds))) {
    stop("Choose a group from the fitted ORA result: ",
         paste(names(input$foregrounds), collapse = ", "), call. = FALSE)
  }
  info <- attr(fit, "enrichment_provenance", exact = TRUE)
  table <- lapply(groups, function(label) {
    reported <- as.character(fit[[1L]]) == term_id
    if ("Cluster" %in% names(fit)) reported <- reported & fit$Cluster == label
    in_pathway <- genes %in% members
    in_analysis <- genes %in% info$background$effective
    contributes <- in_pathway & in_analysis & genes %in% input$foregrounds[[label]]
    data.frame(group = label, term_id = term_id, gene_id = genes,
               in_pathway, in_analysis, contributes,
               term_status = if (any(reported)) "reported" else "unreported")
  })
  out <- dplyr::bind_rows(table)
  attr(out, "method") <- "ORA"
  attr(out, "provenance") <- list(analysis = info, annotation = info$annotation)
  out
}
