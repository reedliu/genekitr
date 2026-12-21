#' Run enrichment on a ranked gene list
#'
#' Use the complete signed ranking to find pathways with genes concentrated at either
#' end.
#' @param genelist Pre-ranked genelist with decreasing order, gene can be
#'   mixed Entrez, Ensembl, symbol or UniProt IDs for the collection's species.
#'   If several IDs are mapped to the same gene after
#'   id conversion (e.g. alias symbols), only the first (highest ranked) one is kept.
#' @param geneset A collection from \pkg{geneset}, with term membership in
#'   \code{geneset} and term names in \code{geneset_name}. When available,
#'   the collection's ID type determines the conversion target.
#'   When a human or mouse Entrez collection contains both an old Gene ID
#'   and its active replacement, the shared reference resolves the pair
#'   before testing. Repeated term and gene pairs count once. See
#'   \code{attr(x, "member_history")} for changes. Collections with a
#'   saved enrichment reference retain their original mapping.
#' @param padj_method One of "BH", "BY", "bonferroni","fdr","hochberg",
#' "holm", "hommel", "none"
#' @param p_cutoff Maximum nominal P value in the reported table, default is 0.05.
#' @param q_cutoff Numeric q-value cutoff, default 0.05. Use \code{NULL} to
#'   retain pathways that pass \code{p_cutoff} regardless of the q-value.
#' @param min_gset_size Numeric of minimal size of each geneset for analyzing,
#'   default is 10.
#' @param max_gset_size Numeric of maximal size of each geneset for analyzing,
#'   default is 500.
#' @param set_seed Use a fixed seed of 1 without changing the caller's random-number state.
#'   With \code{FALSE}, use the current random-number state.
#' @importFrom dplyr pull filter arrange mutate relocate
#' @importFrom stringr str_split
#' @importFrom rlang .data
#'
#' @return A list. Start with \code{gsea_df}, the pathway table. Positive \code{NES}
#'   indicates enrichment near the top of the ranking and negative \code{NES} near the
#'   bottom. \code{p.adjust} accounts for multiple testing and
#'   \code{core_enriched_geneID} lists leading-edge genes. Pass the full list to
#'   \code{plotGSEA()}.
#'   \code{id_mapping} records the original input ID, score, mapped gene ID
#'   and final rank for each input row. \code{core_enriched_input_id} in the
#'   pathway table gives the original IDs for the retained leading-edge rows.
#' @details Calculates weighted, preranked GSEA with \code{fgseaMultilevel()}.
#'   P values are estimated down to \code{1e-10}. The adjusted P values and Storey
#'   q values use all pathways with an estimated P value before report filtering.
#' @seealso \code{\link{simplifyEnrich}} for ORA and GSEA grouping,
#'   \code{\link{viewGO}} for tracing original GO terms.
#'   \href{https://github.com/reedliu/genekitr/blob/v2.0.0/docs/v2/ENRICHMENT.md}{V2 workflow guide}
#' @export
#'
#' @examples
#' \donttest{
#' data("geneList", package = "genekitr")
#' gs <- geneset::getKEGG("hsa")
#' fit <- genGSEA(sort(geneList, decreasing = TRUE), gs, set_seed = TRUE)
#' head(fit$gsea_df[c("Description", "NES", "p.adjust")])
#' }

genGSEA <- function(genelist,
                    geneset,
                    padj_method = "BH",
                    p_cutoff = 0.05,
                    q_cutoff = 0.05,
                    min_gset_size = 10,
                    max_gset_size = 500,
                    set_seed = FALSE){

  #--- args ---#
  if (!is.numeric(genelist) || is.complex(genelist) || !is.null(dim(genelist)) ||
      is.null(names(genelist)) || any(!is.finite(genelist))) {
    stop("Supply a named numeric ranking with finite scores.", call. = FALSE)
  }
  if(missing(geneset)) stop('Please provide gene set...\nWe recommend to use package `geneset` to select available gene set or make new one.')
  genesetType <- geneset$type
  org <- geneset$organism
  geneset <- reconcileEntrezMembers(geneset)
  collection <- enrichmentPathways(geneset)
  context <- enrichmentIdContext(geneset, collection$annotated)
  mapping <- enrichmentMapIds(names(genelist), context)
  mapping$score <- unname(genelist)
  ranked <- which(!is.na(mapping$gene_id))
  ranked <- ranked[order(-mapping$score[ranked], ranked)]
  duplicates <- duplicated(mapping$gene_id[ranked])
  if (any(duplicates)) {
    message(sum(duplicates), " rows map to duplicate gene IDs. Keeping the highest-ranked row for each gene.")
  }
  ranked <- ranked[!duplicates]
  mapping$rank <- match(mapping$input_row_id, ranked)
  mapping$used <- !is.na(mapping$rank)
  genelist <- stats::setNames(mapping$score[ranked], mapping$gene_id[ranked])
  if (!any(mapping$in_gene_set)) {
    stop("No ranking IDs match the gene sets. Check the species and gene ID type.", call. = FALSE)
  }

  pathways <- restrictPathways(collection$pathways, names(genelist))
  pathways <- pathways[lengths(pathways) > 0L]
  # A set that covers the entire ranking has no background for a running-score test.
  max_size <- min(max_gset_size, length(genelist) - 1L)
  if (max_size < min_gset_size || length(unique(genelist)) < 2L) {
    stop("No terms enriched ...", call. = FALSE)
  }
  if (isTRUE(set_seed)) {
    seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    kind <- RNGkind()
    on.exit({
      do.call(RNGkind, as.list(kind))
      if (!is.null(seed)) {
        assign(".Random.seed", seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(1L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  }
  exponent <- 1
  eps <- 1e-10
  fit <- as.data.frame(fgsea::fgseaMultilevel(pathways, genelist,
                                            minSize = min_gset_size, maxSize = max_size,
                                            eps = eps, gseaParam = exponent,
                                            BPPARAM = BiocParallel::SerialParam()))
  fit <- fit[is.finite(fit$pval) & is.finite(fit$NES), , drop = FALSE]
  padj <- if (padj_method == "BH") fit$padj else stats::p.adjust(fit$pval, padj_method)
  keep <- fit$pval <= p_cutoff
  if (!any(keep)) stop("No terms enriched ...", call. = FALSE)
  q <- enrichmentQvalues(fit$pval)
  keep <- if (is.null(q_cutoff)) which(keep) else which(keep & !is.na(q) & q < q_cutoff)
  if (!length(keep)) stop("No terms enriched after qvalue filtering ...", call. = FALSE)
  keep <- keep[order(-abs(fit$NES[keep]))]
  fcs <- gseaResultTable(fit[keep, , drop = FALSE], genelist, geneset$geneset_name,
                         q[keep], padj[keep])

  ## gene ids are kept in the same type as the gene set (e.g. entrez for KEGG/MSigDB, symbol for GO);
  ## for entrez-based gene sets, add "geneID_symbol" for easier interpretation and gene plots in plotEnrich()
  if(identical(context$target, "entrezid") && length(context$organism)){
    new_fcs <- tryCatch(
      fcs %>%
        dplyr::mutate(geneID_symbol = enrichmentSymbols(core_enriched_geneID, context)) %>%
        dplyr::relocate(geneID_symbol, .after = core_enriched_geneID),
      error = function(e) fcs
    )
  }else{
    new_fcs <- fcs
  }

  attr(new_fcs, "annotation") <- attr(geneset, "annotation", exact = TRUE)
  if (length(genesetType) == 1L && genesetType %in% c("bp", "cc", "mf")) {
    attr(new_fcs, "go_ontology") <- genesetType
    attr(new_fcs, "go_organism") <- context$organism
  }
  members <- pathways[fit$pathway[keep]]
  new_fcs$all_enriched_geneID <- vapply(members, paste, collapse = "/", FUN.VALUE = "")
  new_fcs$all_enriched_count <- lengths(members)
  used <- mapping[ranked, ]
  new_fcs$core_enriched_input_id <- enrichmentInputLabels(new_fcs$core_enriched_geneID, used)
  new_fcs$all_enriched_input_id <- enrichmentInputLabels(new_fcs$all_enriched_geneID, used)

  ## save as list
  genelist_df <- data.frame(ID = names(genelist), logfc = genelist, input_id = used$input_id)
  exponent = data.frame(exponent = exponent)
  org = data.frame(org = org)
  new_geneset <- geneset$geneset

  res <- list(gsea_df = new_fcs, genelist = genelist_df, geneset = new_geneset, exponent = exponent, org = org, id_mapping = mapping)


  statistics <- fit[c("pathway", "ES", "NES", "pval")]
  statistics$padj <- padj
  attr(res, "gsea_statistics") <- statistics

  attr(res, "member_history") <- attr(geneset, "member_history", exact = TRUE)
  enrichmentProvenance(
    res, "GSEA", geneset, context$id_type, genelist,
    parameters = list(padj_method = padj_method, p_cutoff = p_cutoff, q_cutoff = q_cutoff,
                      min_gset_size = min_gset_size, max_gset_size = max_gset_size,
                      set_seed = set_seed, seed = if (isTRUE(set_seed)) 1L else NULL,
                      eps = eps, n_perm_simple = 1000L),
    background = list(type = "ranked_list", size = length(genelist))
  )

}
