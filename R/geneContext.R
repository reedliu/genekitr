#' Inspect the evidence for one gene
#'
#' Trace a gene through a \code{cellEnrich()} result or look up a human gene in public
#' sources.
#' @param fit Optional result from \code{cellEnrich()}, or a gene ID for a
#'   public-source query.
#' @param gene_id One canonical gene ID in the gene-set namespace for a
#'   supplied \code{fit}. Public atlases accept a human gene symbol or Ensembl gene
#'   ID. TCGA also accepts Entrez Gene IDs.
#' @param atlas Optional public datasets. Use \code{"gtex"} for GTEx v8 tissue
#'   medians, \code{"tcga"} for a TCGA study in cBioPortal, or \code{"immune"} for
#'   Human Protein Atlas Blood Atlas specificity. Supply one name or a vector.
#' @param study TCGA PanCancer Atlas study identifier. Defaults to the breast
#'   cancer study. Set this to the study that matches the research question.
#' @param literature Optional disease or model phrases to pass to
#'   \code{getPubmed(evidence = TRUE)}. Use a symbol or a gene resolved by an atlas.
#'
#' @return A list. For an analysis, \code{coverage} shows which groups have input
#'   evidence, \code{rows} gives the original statistics and \code{pathways} lists the
#'   pathways the gene helped drive. For public queries, \code{atlas} holds each
#'   source's data and \code{literature} holds PubMed evidence when requested.
#' @details Coverage distinguishes observed rows, unresolved mapping candidates
#'   and genes absent from the input. Check \code{rows} for statistics,
#'   duplicate exclusions and effective background membership. An absent row
#'   gives no information about whether the gene is expressed in that group.
#'   Public sources describe different specimens and measurement scales. The
#'   Blood Atlas may report a specificity classification without cell-level
#'   values. Its cell values, when available, cover the reported enriched cells.
#'   The TCGA sample-level values come from the selected expression profile.
#' @seealso \code{cellEnrich()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#gencontext}{Online function guide}
#' @export
#' @examples
#' \donttest{
#' x <- genContext("TP53", atlas = "gtex")
#' head(x$atlas$gtex$data)
#' }
genContext <- function(fit = NULL, gene_id, atlas = NULL,
                        study = "brca_tcga_pan_can_atlas_2018", literature = NULL) {
  if (missing(gene_id) && !is.null(fit) && !is.list(fit)) {
    gene_id <- fit
    fit <- NULL
  }
  if (!(is.character(gene_id) || is.numeric(gene_id)) || is.complex(gene_id) ||
      length(gene_id) != 1L || is.na(gene_id) || !nzchar(trimws(gene_id))) {
    stop("Supply one canonical gene ID.", call. = FALSE)
  }
  gene_id <- trimws(as.character(gene_id))
  if (is.null(fit) && !length(atlas) && !length(literature)) {
    stop("Supply 'fit', one or more public datasets in 'atlas', or 'literature'.",
         call. = FALSE)
  }
  result <- if (is.null(fit)) list(gene_id = gene_id) else cellGeneContext(fit, gene_id)
  if (length(atlas)) {
    atlas <- unique(match.arg(atlas, c("gtex", "tcga", "immune"), several.ok = TRUE))
    if ("tcga" %in% atlas &&
        (!is.character(study) || length(study) != 1L || is.na(study) ||
         !grepl("^[a-z0-9]+_tcga_pan_can_atlas_2018$", study))) {
      stop("Supply a TCGA PanCancer Atlas study ID, such as 'brca_tcga_pan_can_atlas_2018'.",
           call. = FALSE)
    }
    result$atlas <- stats::setNames(lapply(atlas, function(x) contextAtlas(gene_id, x, study)), atlas)
  }
  if (length(literature)) {
    symbols <- unique(unlist(lapply(result$atlas, "[[", "gene"), use.names = FALSE))
    if (length(symbols) > 1L) {
      stop("The atlases resolved different symbols. Query the literature using a verified symbol.",
           call. = FALSE)
    }
    symbol <- if (length(symbols)) symbols else gene_id
    if (grepl("^(ENSG[0-9]+(\\.[0-9]+)?|[0-9]+)$", symbol)) {
      stop("Use a gene symbol for the literature search.", call. = FALSE)
    }
    result$literature <- tryCatch(
      getPubmed(symbol, literature, evidence = TRUE)[[1L]],
      error = function(e) list(status = "unavailable", message = conditionMessage(e))
    )
  }
  result
}

cellGeneContext <- function(fit, gene_id) {
  if (!is.list(fit) || !is.data.frame(fit$row_audit) || !is.data.frame(fit$drivers)) {
    stop("Supply a result from cellEnrich().", call. = FALSE)
  }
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

#' @rdname genContext
#' @export
geneContext <- genContext
