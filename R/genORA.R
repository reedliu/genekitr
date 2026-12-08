#' Test a selected gene list for pathway enrichment
#'
#' Find pathways with more selected genes than expected from the eligible background.
#' @param id A vector of gene id which can be entrezid, ensembl, symbol or uniprot.
#' @param geneset A collection from the \pkg{geneset} package, with term
#'   membership in \code{geneset} and term names in \code{geneset_name}.
#' @param group_list A list of gene group information, default is NULL.
#' @param padj_method One of "BH", "BY", "bonferroni","fdr","hochberg",
#' "holm", "hommel", "none"
#' @param p_cutoff Numeric of cutoff for both unadjusted and adjusted pvalue, default is 0.05.
#' @param q_cutoff Numeric of cutoff for qvalue, default is 0.15.
#' @param min_gset_size Numeric of minimal size of each geneset for analyzing,
#'   default is 10.
#' @param max_gset_size Numeric of maximal size of each geneset for analyzing,
#'   default is 500.
#' @param universe Character of background genes. If missing, all genes in
#'   the gene sets will be used. A supplied universe is restricted to annotated genes.
#' @importFrom dplyr pull filter arrange mutate relocate
#' @importFrom stringr str_split str_to_sentence
#' @importFrom rlang .data
#'
#' @return A data frame with one row per reported pathway and group. \code{Count} counts
#'   selected pathway members, \code{geneID} names them and \code{p.adjust} accounts for
#'   multiple testing. The background and analysis settings are stored in the
#'   \code{enrichment_provenance} attribute. Use \code{plotEnrich()} to display selected
#'   rows.
#' @details Uses a one-sided hypergeometric test. The adjustment includes
#'   pathways within the size limits that contain at least one selected gene.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#genora}{Online function guide}
#' @export
#'
#' @examples
#' \donttest{
#' data("geneList", package = "genekitr")
#' gs <- geneset::getKEGG("hsa")
#' hits <- names(geneList)[abs(geneList) > 1.5]
#' ora <- genORA(hits, gs, universe = names(geneList))
#' head(ora[c("Description", "Count", "p.adjust")])
#' }

genORA <- function(id,
                   geneset,
                   group_list = NULL,
                   padj_method = "BH",
                   p_cutoff = 0.05,
                   q_cutoff = 0.15,
                   min_gset_size = 10,
                   max_gset_size = 500,
                   universe){

  #--- args ---#
  id <- as.character(id)
  if (missing(universe)) universe <- NULL
  if(missing(geneset)) stop('Please provide gene set...\nWe recommend to use package `geneset` to select available gene set or make new one.')
  background_type <- if (is.null(universe)) "geneset" else "user"
  enrichment_ids <- "unspecified"

  # some gene sets are made of gene symbol, so input genes should be converted to symbol
  genesetType <- geneset$type
  transToSym <- ifelse(genesetType %in% c("enrichrdb","bp","mf","cc","covid19"), TRUE, FALSE)

  org <- geneset$organism
  rareOrg <- TRUE

  tryCatch(
    {
      ens_org <- mapEnsOrg(org)
      keyType <- gentype(id = id, org = ens_org)
      if(!is.null(universe)) UnikeyType <- gentype(id = universe, org = ens_org)
      rareOrg <- FALSE

      #--- initialize ---#
      # input id must be symbol or entrezid for id_dat gene sets

      if(transToSym){
        id_dat <- suppressMessages(transId(id, "symbol", ens_org, unique = T))
        id <- id_dat$symbol
        if (!is.null(universe) ) {
          if(UnikeyType != "SYMBOL")
            universe <- suppressMessages(transId(universe, transTo = "symbol", ens_org, unique = T)) %>% dplyr::pull(symbol)
        }
      }else if(keyType != "ENTREZID"){
        id_dat <- suppressMessages(transId(id, "entrezid", ens_org, unique = T))
        id <- id_dat$entrezid
        if (!is.null(universe) ) {
          if(UnikeyType != "ENTREZID")
            universe <- suppressMessages(transId(universe, transTo = "entrezid", ens_org, unique = T)) %>% dplyr::pull(entrezid)
        }
      }else if(keyType == "ENTREZID"){
        id_dat <- suppressMessages(transId(id, "symbol", ens_org, unique = T)) %>%
          dplyr::relocate(input_id,.after = symbol)
        id <- id_dat$input_id
        if (!is.null(universe) ) {
          if(UnikeyType != "ENTREZID")
            universe <- suppressMessages(transId(universe, transTo = "entrezid", ens_org, unique = T)) %>% dplyr::pull(entrezid)
        }
      }
      enrichment_ids <- if (transToSym) "SYMBOL" else "ENTREZID"
    },
    error = function(e) {
      ens_org <- org
      transToSym <- FALSE

    }
  )



  collection <- enrichmentPathways(geneset)
  effective_background <- collection$annotated
  if (is.character(universe)) {
    supplied <- unique(universe[!is.na(universe) & nzchar(universe)])
    effective_background <- if (isTRUE(getOption("enrichment_force_universe", FALSE))) {
      supplied
    } else {
      intersect(effective_background, supplied)
    }
  } else if (!is.null(universe)) {
    message("`universe` is not in character and will be ignored...")
  }
  pathways <- lapply(collection$pathways, intersect, y = effective_background)
  sizes <- lengths(pathways)
  pathways <- pathways[sizes >= min_gset_size & sizes <= max_gset_size]
  run_ora <- function(genes) {
    runORA(genes, pathways, effective_background, geneset$geneset_name,
           padj_method, p_cutoff, q_cutoff)
  }
  if (is.null(group_list)) {
    ora <- run_ora(id)
  } else {
    ## WITH GROUP INFO
    df <- as.data.frame(group_list)
    if(nrow(df) != length(id)) stop('Please check "group_list"! It should have the same length of elements as input id.')
    df$id = id

    if(ncol(df) >2 ){
      df <- df %>%
        dplyr::mutate(Cluster = apply(df[,1:(ncol(df)-1)],1,paste,collapse="."))
    }else{
      df <- df %>%
        dplyr::mutate(Cluster = .[[1]])
    }

    groups <- split(df$id, df$Cluster)
    results <- Map(function(ids, label) {
      result <- run_ora(ids)
      if (is.null(result) || !nrow(result)) return(NULL)
      result$Cluster <- label
      dplyr::relocate(result, Cluster, .after = ID)
    }, groups, names(groups))
    ora <- dplyr::bind_rows(results)
  }

  #--- post-process ---#
  if (nrow(as.data.frame(ora)) == 0) {
    stop("No terms enriched ...")
  }else{
    ora = as.data.frame(ora)
  }

  ## transToSym means geneset in "enrichrdb","go" and "covid19"
  if(!transToSym && !rareOrg){
    # part 1-1
    if(keyType != "SYMBOL"){
      # part 1-1-1
      if(keyType == 'ENTREZID'){
        new_geneID <- get_symbol(ora$geneID,ens_org)
        new_ora <- ora %>%
          dplyr::mutate(geneID_symbol = new_geneID) %>%
          dplyr::relocate(geneID_symbol, .after = geneID)
      }else{
        # part 1-1-2
        old_geneID <- replace_id(id_dat,ora$geneID)
        new_geneID <- get_symbol(ora$geneID,ens_org)
        new_ora <- ora %>%
          dplyr::mutate(geneID_symbol = new_geneID) %>%
          dplyr::mutate(geneID = old_geneID) %>%
          dplyr::relocate(geneID_symbol, .after = geneID)
      }
      # part 1-2
    }else{
      # new_ora <- ora
      old_geneID <- replace_id(id_dat,ora$geneID)
      # new_geneID <- get_symbol(ora$geneID,ens_org)
      new_ora <- ora %>%
        dplyr::mutate(geneID = old_geneID)
    }

    # part 2
  }else if(!rareOrg){
    # # part 2-1
    # if(keyType != "SYMBOL" ){
    #   old_geneID <- replace_id(id_dat,ora$geneID)
    #   new_ora <- ora %>%
    #     dplyr::mutate(geneID_symbol = geneID) %>%
    #     dplyr::mutate(geneID = old_geneID) %>%
    #     dplyr::relocate(geneID_symbol, .after = geneID)
    # }else{
    #   # part 2-2
    #   new_ora <- ora
    # }
    old_geneID <- replace_id(id_dat,ora$geneID)
    new_ora <- ora %>%
      dplyr::mutate(geneID_symbol = geneID) %>%
      dplyr::mutate(geneID = old_geneID) %>%
      dplyr::relocate(geneID_symbol, .after = geneID)

  }else{
    new_ora <- ora
  }

  # if symbol has no alias
  if(identical(new_ora$geneID,new_ora$geneID_symbol) && !rareOrg){
    new_ora <- new_ora %>% dplyr::select(-geneID_symbol)
  }

  ## add fold enrcih/rich factor
  new_ora <- new_ora %>%
    calcFoldEnrich() %>%
    asEnrich() %>%
    dplyr::mutate(RichFactor = Count / as.numeric(sub("/\\d+", "", BgRatio)))


  ## modify id column name for GO
  if(!rareOrg){
    bioc_org <- ensOrg_name_data() %>%
      dplyr::filter(tolower(latin_short_name) %in% geneset$organism) %>%
      dplyr::pull(bioc_name) %>%
      stringr::str_to_sentence()
  }

  if(genesetType %in% c('bp','cc','mf') && !rareOrg){
    colnames(new_ora)[1] = paste0(bioc_org,'_',toupper(genesetType),'_ID')
  }else if(genesetType %in% c('bp','cc','mf') && rareOrg){
    colnames(new_ora)[1] = paste0(org,'_',toupper(genesetType),'_ID')
  }

  attr(new_ora, "ora_membership") <- list(
    pathways = collection$pathways[unique(as.character(new_ora[[1L]]))],
    foregrounds = if (is.null(group_list)) list(all = id) else groups
  )

  enrichmentProvenance(
    new_ora, "ORA", geneset, enrichment_ids, list(id = id, group = group_list),
    parameters = list(padj_method = padj_method, p_cutoff = p_cutoff, q_cutoff = q_cutoff,
                      min_gset_size = min_gset_size, max_gset_size = max_gset_size),
    background = list(type = background_type, supplied = universe, effective = effective_background)
  )

}



