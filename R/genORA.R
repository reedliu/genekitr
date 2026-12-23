#' Test a selected gene list for pathway enrichment
#'
#' Find pathways with more selected genes than expected from the eligible background.
#' @param id A vector of gene IDs. Entrez, Ensembl, symbol and UniProt IDs for
#'   the same species can be mixed when the annotation supports them.
#' @param geneset A collection from the \pkg{geneset} package, with term
#'   membership in \code{geneset} and term names in \code{geneset_name}.
#'   When a human or mouse Entrez collection contains both an old Gene ID
#'   and its active replacement, the shared reference resolves the pair
#'   before testing. Repeated term and gene pairs count once. See
#'   \code{attr(x, "member_history")} for changes. Collections with a
#'   saved enrichment reference retain their original mapping.
#' @param group_list An optional grouping vector or table with one row per
#'   input ID. Multiple grouping columns are joined with a period.
#' @param padj_method One of "BH", "BY", "bonferroni","fdr","hochberg",
#' "holm", "hommel", "none"
#' @param p_cutoff Numeric of cutoff for both unadjusted and adjusted pvalue, default is 0.05.
#' @param q_cutoff Numeric of cutoff for qvalue, default is 0.15.
#' @param min_gset_size Numeric of minimal size of each geneset for analyzing,
#'   default is 10.
#' @param max_gset_size Numeric of maximal size of each geneset for analyzing,
#'   default is 500.
#' @param universe Vector of background gene IDs. With \code{NULL}, all genes in
#'   the gene sets will be used. A supplied universe is restricted to annotated genes.
#'   Background IDs are mapped using the same rules as the selected IDs.
#' @param on_empty Use \code{"error"} (the default) to stop when no results are
#'   reported, or \code{"return"} to get an empty table with its diagnostics and
#'   export data. The error has class \code{genekitr_empty_enrichment} and a
#'   \code{diagnostics} field.
#' @importFrom dplyr pull filter arrange mutate relocate
#' @importFrom stringr str_split str_to_sentence
#' @importFrom rlang .data
#'
#' @return A data frame with one row per reported pathway and group. \code{Count} counts
#'   selected pathway members, \code{geneID} names them and \code{p.adjust} accounts for
#'   multiple testing. \code{geneID_input} lists their original input IDs.
#'   The \code{id_mapping} attribute records each selected and background input row.
#'   The background and analysis settings are stored in the
#'   \code{enrichment_provenance} attribute. The \code{enrichment_diagnostics}
#'   attribute explains coverage and filtering for each group. Use
#'   \code{exportEnrich()} to save and replay the analysis, or \code{plotEnrich()}
#'   to display selected rows.
#' @details Uses a one-sided hypergeometric test. The adjustment includes
#'   pathways within the size limits that contain at least one selected gene.
#' @seealso \code{\link{simplifyEnrich}} for ORA and GSEA grouping,
#'   \code{\link{viewGO}} for tracing original GO terms.
#'   \href{https://github.com/reedliu/genekitr/blob/v2.0.0/docs/v2/ENRICHMENT.md}{V2 workflow guide}
#' @export
#'
#' @examples
#' \dontrun{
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
                   universe = NULL,
                   on_empty = c("error", "return")){

  #--- args ---#
  id <- as.character(id)
  on_empty <- match.arg(on_empty)
  if(missing(geneset)) stop('Please provide gene set...\nWe recommend to use package `geneset` to select available gene set or make new one.')
  if (!is.null(dim(universe)) ||
      (!is.null(universe) && !is.factor(universe) && !is.numeric(universe) && !is.character(universe))) {
    stop("Supply 'universe' as a vector of background gene IDs, for example de$gene_id.",
         call. = FALSE)
  }
  if (!is.null(universe)) universe <- as.character(universe)
  background_type <- if (is.null(universe)) "geneset" else "user"
  genesetType <- geneset$type
  org <- geneset$organism
  geneset <- reconcileEntrezMembers(geneset)
  collection <- enrichmentPathways(geneset)
  context <- enrichmentIdContext(geneset, collection$annotated)
  # Map foreground and background with the same reference and namespace.
  mapping <- enrichmentMapIds(c(id, universe), context)
  foreground <- mapping[seq_along(id), , drop = FALSE]
  background <- mapping[length(id) + seq_along(universe), , drop = FALSE]
  id <- foreground$gene_id

  effective_background <- collection$annotated
  if (!is.null(universe)) {
    supplied <- unique(background$gene_id[!is.na(background$gene_id)])
    effective_background <- if (isTRUE(getOption("enrichment_force_universe", FALSE))) {
      supplied
    } else {
      intersect(effective_background, supplied)
    }
  }
  pathways <- if (is.null(universe)) collection$pathways else
    restrictPathways(collection$pathways, effective_background)
  sizes <- lengths(pathways)
  pathways <- pathways[sizes >= min_gset_size & sizes <= max_gset_size]
  foreground$group <- rep("all", nrow(foreground))
  if (!is.null(group_list)) {
    df <- as.data.frame(group_list)
    if (!ncol(df) || nrow(df) != length(id)) {
      stop("Please check 'group_list'. It should have the same length as input id.", call. = FALSE)
    }
    foreground$group <- if (ncol(df) > 1L) {
      apply(df, 1L, paste, collapse = ".")
    } else as.character(df[[1L]])
  }
  groups <- if (is.null(group_list)) list(all = id) else split(id, foreground$group)
  replay_groups <- if (length(groups)) groups else list(all = character())
  inputs <- list(groups = replay_groups, pathways = pathways, background = effective_background,
                 term_names = geneset$geneset_name, padj_method = padj_method,
                 p_cutoff = p_cutoff, q_cutoff = q_cutoff)
  runs <- do.call(runORAGroups, inputs)
  annotated_groups <- match(foreground$group[foreground$in_gene_set], names(replay_groups))
  annotated <- if (length(groups)) tabulate(annotated_groups, nbins = length(groups)) else
    sum(foreground$in_gene_set)
  diagnostics <- do.call(rbind, Map(function(run, ids, label, annotated_rows) {
    status <- if (length(groups)) run$status else "no_groups"
    diagnostic_ids <- if (length(groups)) ids else id
    enrichmentDiagnosticsRow(label, status, diagnostic_ids, annotated_rows, length(pathways),
                             run$n_used, length(effective_background), run$n_tested,
                             run$n_pass_p, nrow(run$table))
  }, runs, replay_groups, names(replay_groups), annotated))
  if (!any(diagnostics$reported_sets) && on_empty == "error") stopEmptyEnrichment(diagnostics)
  grouped <- !is.null(group_list)
  ora <- oraSingleTable(runs, grouped)
  new_ora <- as.data.frame(ora)
  if (nrow(new_ora) && identical(context$target, "entrezid") && length(context$organism)) {
    symbols <- tryCatch(enrichmentSymbols(new_ora$geneID, context), error = function(e) NULL)
    if (!is.null(symbols)) new_ora$geneID_symbol <- symbols
  } else if (identical(context$target, "symbol")) {
    new_ora$geneID_symbol <- new_ora$geneID
  }

  labels <- if (is.null(group_list)) rep("all", nrow(new_ora)) else as.character(new_ora$Cluster)
  # Show the original IDs for each group without changing the calculation IDs.
  new_ora$geneID_input <- character(nrow(new_ora))
  for (group in unique(labels)) {
    rows <- which(labels == group)
    new_ora$geneID_input[rows] <- enrichmentInputLabels(new_ora$geneID[rows],
      foreground[which(foreground$group == group), ])
  }

  if (any(genesetType %in% c("bp", "cc", "mf"))) {
    bioc_org <- ensOrg_name_data() %>%
      dplyr::filter(tolower(latin_short_name) %in% tolower(context$organism)) %>%
      dplyr::pull(bioc_name) %>%
      stringr::str_to_sentence()
    label <- if (length(bioc_org) == 1L && !is.na(bioc_org)) bioc_org else org
    colnames(new_ora)[1L] <- paste0(label, "_", toupper(genesetType), "_ID")
  }

  foreground$role <- rep("foreground", nrow(foreground))
  background$role <- rep("background", nrow(background))
  background$group <- rep(NA_character_, nrow(background))
  background$input_row_id <- seq_len(nrow(background))
  foreground$used <- foreground$gene_id %in% effective_background & !is.na(foreground$group)
  background$used <- background$gene_id %in% effective_background
  audit <- rbind(foreground, background)
  attr(audit, "annotation_version") <- attr(mapping, "annotation_version", exact = TRUE)
  attr(new_ora, "id_mapping") <- audit
  attr(new_ora, "enrichment_diagnostics") <- diagnostics
  attr(new_ora, "enrichment_replay") <- list(method = "genORA", grouped = grouped,
                                            inputs = inputs, expected = runs)
  attr(new_ora, "ora_membership") <- list(
    pathways = collection$pathways[unique(as.character(new_ora[[1L]]))],
    foregrounds = if (is.null(group_list)) list(all = id) else groups
  )

  attr(new_ora, "member_history") <- attr(geneset, "member_history", exact = TRUE)
  enrichmentProvenance(
    new_ora, "ORA", geneset, context$id_type, list(id = id, group = group_list),
    parameters = list(padj_method = padj_method, p_cutoff = p_cutoff, q_cutoff = q_cutoff,
                      min_gset_size = min_gset_size, max_gset_size = max_gset_size),
    background = list(type = background_type, supplied = if (is.null(universe)) NULL else background$gene_id,
                      effective = effective_background)
  )

}



