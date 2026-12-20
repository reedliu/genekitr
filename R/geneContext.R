#' Inspect a gene across groups in a cell enrichment result
#'
#' @param fit Result from \code{cellEnrichment()}.
#' @param gene_id One canonical gene ID in the gene-set namespace.
#'
#' @return A list with the gene ID, coverage per group, original DE statistics,
#'   mapping decisions, unresolved candidate evidence, and pathways driven by the gene.
#'   Pathway rows include the term's test status and adjusted P value.
#' @details Coverage distinguishes observed rows, unresolved mapping candidates
#'   and genes absent from the input. Check \code{rows} for statistics,
#'   duplicate exclusions and effective background membership. An absent row
#'   gives no information about whether the gene is expressed in that group.
#' @seealso \code{cellEnrichment()}
#' @export
geneContext <- function(fit, gene_id) {
  if (!is.list(fit) || !is.data.frame(fit$row_audit) || !is.data.frame(fit$drivers)) {
    stop("Supply a result from cellEnrichment().", call. = FALSE)
  }
  if (!(is.character(gene_id) || is.numeric(gene_id)) || is.complex(gene_id) ||
      length(gene_id) != 1L || is.na(gene_id) || !nzchar(trimws(gene_id))) {
    stop("Supply one canonical gene ID.", call. = FALSE)
  }
  gene_id <- trimws(as.character(gene_id))
  audit <- fit$row_audit
  rows <- audit[audit$gene_id %in% gene_id, , drop = FALSE]
  candidates <- fit$mapping$candidates
  if (!is.null(candidates)) {
    ambiguous <- audit$input_row_id[audit$mapping_status == "ambiguous"]
    candidates <- candidates[candidates$candidate_gene_id == gene_id &
                               candidates$input_row_id %in% ambiguous, , drop = FALSE]
    candidates$group <- audit$group[candidates$input_row_id]
  }
  groups <- unique(audit$group)
  status <- rep("absent_from_input", length(groups))
  status[groups %in% candidates$group] <- "unresolved_candidate"
  status[groups %in% rows$group] <- "observed"
  pathways <- fit$drivers[fit$drivers$gene_id == gene_id, , drop = FALSE]
  terms <- fit$results[c("group", "term_id", "status", "p_adjust", "significant")]
  pathways <- merge(pathways, terms, by = c("group", "term_id"))
  list(gene_id = gene_id,
       coverage = data.frame(group = groups, status = status,
                             in_effective_background =
                               groups %in% rows$group[rows$in_effective_background]),
       rows = rows, mapping = fit$mapping$mapping[rows$input_row_id, , drop = FALSE],
       candidates = candidates, pathways = pathways)
}
