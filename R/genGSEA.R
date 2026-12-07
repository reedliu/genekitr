#' Run enrichment on a ranked gene list
#'
#' Use the complete signed ranking to find pathways with genes concentrated at either
#' end.
#' @param genelist Pre-ranked genelist with decreasing order, gene can be
#'   entrez, ensembl or symbol. If several ids are mapped to the same gene after
#'   id conversion (e.g. alias symbols), only the first (highest ranked) one is kept.
#' @param geneset A collection from \pkg{geneset}, with term membership in
#'   \code{geneset} and term names in \code{geneset_name}.
#' @param padj_method One of "BH", "BY", "bonferroni","fdr","hochberg",
#' "holm", "hommel", "none"
#' @param p_cutoff Maximum nominal P value in the reported table, default is 0.05.
#' @param q_cutoff Numeric of cutoff for qvalue, default is 0.05.
#' @param min_gset_size Numeric of minimal size of each geneset for analyzing,
#'   default is 10.
#' @param max_gset_size Numeric of maximal size of each geneset for analyzing,
#'   default is 500.
#' @param set_seed Use a fixed seed of 1 without changing the caller's random-number state.
#'   With \code{FALSE}, use the current random-number state.
#' @importFrom dplyr pull filter arrange mutate relocate
#' @importFrom stringr str_split
#' @importFrom geneset getEnrichrdb getGO getHgDisease getKEGG getMesh getMsigdb getReactome getWiki
#' @importFrom rlang .data
#'
#' @return A list. Start with \code{gsea_df}, the pathway table. Positive \code{NES}
#'   indicates enrichment near the top of the ranking and negative \code{NES} near the
#'   bottom. \code{p.adjust} accounts for multiple testing and
#'   \code{core_enriched_geneID} lists leading-edge genes. Pass the full list to
#'   \code{plotGSEA()}.
#' @details Calculates weighted, preranked GSEA with \code{fgseaMultilevel()}.
#'   P values are estimated down to \code{1e-10}. The adjusted P values and Storey
#'   q values use all pathways with an estimated P value before report filtering.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#gengsea}{Online function guide}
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
  id <- as.character(names(genelist))
  if(missing(geneset)) stop('Please provide gene set...\nWe recommend to use package `geneset` to select available gene set or make new one.')
  enrichment_ids <- "unspecified"

  genesetType <- geneset$type
  transToSym <- ifelse(genesetType %in% c("enrichrdb","bp",'mf','cc',"covid19"), TRUE, FALSE)

  org <- geneset$organism
  ens_org <- NULL

  tryCatch(
    {
      ens_org <- tryCatch( mapEnsOrg(org), error = function(e) NULL)
      if(is.null(ens_org)) stop('Please make sure the gene types of genelist and geneset are the same.')
      keyType <- gentype(id = id, org = ens_org)

      #--- initialize ---#
      # input id must be symbol or entrezid for c gene sets

      if(transToSym){
        id_dat <- suppressMessages(transId(id, "symbol", ens_org, unique = T))
        genelist <- genelist[names(genelist)%in%id_dat$input_id]
        names(genelist) <- id_dat$symbol[match(names(genelist), id_dat$input_id)]
      }else if(keyType != "ENTREZID"){
        id_dat <- suppressMessages(transId(id, "entrezid", ens_org, unique = T))
        genelist <- genelist[names(genelist)%in%id_dat$input_id]
        names(genelist) <- id_dat$entrezid[match(names(genelist), id_dat$input_id)]
      }else if(keyType == "ENTREZID"){
        id_dat <- suppressMessages(transId(id, "symbol", ens_org, unique = T)) %>%
          dplyr::relocate(input_id,.after = symbol)
        genelist <- genelist[names(genelist)%in%id_dat$input_id]
        # id <- id_dat$input_id
      }

      enrichment_ids <- if (transToSym) "SYMBOL" else "ENTREZID"
    },
    error = function(e) {
      ens_org <- org
      transToSym <- FALSE

    }
  )

  #--- remove duplicated genes after id conversion ---#
  # e.g. alias symbols are mapped to the same entrez id, GSEA does not allow duplicated gene names;
  # genelist is pre-ranked, so the first (highest ranked) one is kept
  genelist <- sort(genelist[!is.na(names(genelist)) & nzchar(names(genelist))],
                   decreasing = TRUE)
  if(any(duplicated(names(genelist)))){
    message(sum(duplicated(names(genelist))),
            " gene ids are mapped to the same gene after id conversion, only the first one of each is kept...")
    genelist <- genelist[!duplicated(names(genelist))]
  }




  pathways <- enrichmentPathways(geneset, names(genelist))$pathways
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
  keep <- which(keep & !is.na(q) & q < q_cutoff)
  if (!length(keep)) stop("No terms enriched after qvalue filtering ...", call. = FALSE)
  keep <- keep[order(-abs(fit$NES[keep]))]
  fcs <- gseaResultTable(fit[keep, , drop = FALSE], genelist, geneset$geneset_name,
                         q[keep], padj[keep])

  ## gene ids are kept in the same type as the gene set (e.g. entrez for KEGG/MSigDB, symbol for GO);
  ## for entrez-based gene sets, add "geneID_symbol" for easier interpretation and gene plots in plotEnrich()
  if(!transToSym && !is.null(ens_org)){
    new_fcs <- tryCatch(
      fcs %>%
        dplyr::mutate(geneID_symbol = get_symbol(core_enriched_geneID, ens_org)) %>%
        dplyr::relocate(geneID_symbol, .after = core_enriched_geneID),
      error = function(e) fcs
    )
  }else{
    new_fcs <- fcs
  }

  ## modify id column name for GO (same style as genORA, e.g. "Hs_BP_ID", so that simplifyGO() and GO plots work)
  if(genesetType %in% c('bp','cc','mf')){
    bioc_org <- ensOrg_name_data() %>%
      dplyr::filter(tolower(latin_short_name) %in% tolower(org)) %>%
      dplyr::pull(bioc_name) %>%
      stringr::str_to_sentence()
    if(length(bioc_org) == 1 && !is.na(bioc_org)){
      colnames(new_fcs)[1] = paste0(bioc_org,'_',toupper(genesetType),'_ID')
    }else{
      colnames(new_fcs)[1] = paste0(org,'_',toupper(genesetType),'_ID')
    }
  }

  members <- pathways[fit$pathway[keep]]
  new_fcs$all_enriched_geneID <- vapply(members, paste, collapse = "/", FUN.VALUE = "")
  new_fcs$all_enriched_count <- lengths(members)

  ## save as list
  genelist_df = data.frame(ID = names(genelist), logfc = genelist)
  exponent = data.frame(exponent = exponent)
  org = data.frame(org = org)
  new_geneset <- geneset$geneset

  res <- list(gsea_df = new_fcs, genelist = genelist_df, geneset = new_geneset,  exponent = exponent, org = org)


  statistics <- fit[c("pathway", "ES", "NES", "pval")]
  statistics$padj <- padj
  attr(res, "gsea_statistics") <- statistics

  enrichmentProvenance(
    res, "GSEA", geneset, enrichment_ids, genelist,
    parameters = list(padj_method = padj_method, p_cutoff = p_cutoff, q_cutoff = q_cutoff,
                      min_gset_size = min_gset_size, max_gset_size = max_gset_size,
                      set_seed = set_seed, seed = if (isTRUE(set_seed)) 1L else NULL,
                      eps = eps, n_perm_simple = 1000L),
    background = list(type = "ranked_list", size = length(genelist))
  )

}



