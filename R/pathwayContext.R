contextPathway <- function(fit, term_id, ids, group) {
  genes <- pathwayGenes(fit, term_id, gene_id = ids, group = group)
  if (is.null(ids)) {
    selected <- unique(genes$gene_id[genes$contributes %in% TRUE])
    if (!length(selected)) {
      stop("No contributing genes are available for this term and group. Supply 'gene_id' to trace a specific gene.",
           call. = FALSE)
    }
    genes <- genes[genes$gene_id %in% selected, , drop = FALSE]
  }
  provenance <- attr(genes, "provenance", exact = TRUE)
  method <- attr(genes, "method", exact = TRUE)
  analysis <- provenance$analysis
  collection <- fit$inputs$geneset
  annotation <- provenance$annotation
  if (!is.list(annotation)) annotation <- NULL
  type <- if (is.list(collection) && !is.data.frame(collection)) collection$type
  organism <- if (is.list(collection) && !is.data.frame(collection)) collection$organism
  info <- list(method = method, term_id = term_id,
               organism = annotation$organism %||% analysis$organism %||% organism,
               collection = analysis$collection %||% type, id_type = analysis$id_type %||% annotation$id_type,
               geneset_sha256 = analysis$geneset_sha256, input_sha256 = analysis$input_sha256,
               annotation = annotation,
               parameters = analysis$parameters %||% fit$inputs[intersect(
                 names(fit$inputs), c("min_gset_size", "max_gset_size", "fdr_cutoff",
                                      "adjust_scope", "ora_background", "ranked_scope",
                                      "seed", "n_perm_simple"))],
               software = analysis$software %||% analysis)
  list(pathway_genes = genes, pathway_results = contextPathwayResults(fit, genes, method),
       analysis_ids = contextPathwayIds(fit, genes, method), provenance = info)
}

contextPathwayResults <- function(fit, genes, method) {
  groups <- unique(genes[c("group", "term_id", "term_status")])
  names(groups)[3L] <- "status"
  term <- groups$term_id[1L]
  if (is.data.frame(fit$results)) {
    stats <- fit$results[fit$results$term_id == term & fit$results$group %in% groups$group, , drop = FALSE]
    return(stats[match(groups$group, stats$group), , drop = FALSE])
  }
  info <- attr(fit, "enrichment_provenance", exact = TRUE)
  if (method == "ORA") {
    group <- if ("Cluster" %in% names(fit)) fit$Cluster else rep("all", nrow(fit))
    rows <- which(as.character(fit[[1L]]) == term)
    row <- rows[match(groups$group, group[rows])]
    inputs <- attr(fit, "ora_membership", exact = TRUE)
    groups$background_size <- length(info$background$effective)
    groups$foreground_size <- vapply(inputs$foregrounds[groups$group], function(ids) {
      length(intersect(ids, info$background$effective))
    }, integer(1L))
    groups$overlap <- fit$Count[row]
    groups$p_value <- fit$pvalue[row]
    groups$p_adjust <- fit$p.adjust[row]
    groups$q_value <- fit$qvalue[row]
  } else {
    stats <- attr(fit, "gsea_statistics", exact = TRUE)
    reported <- fit$gsea_df
    if (is.null(stats)) {
      stats <- data.frame(pathway = reported[[1L]], NES = reported$NES,
                          pval = reported$pvalue, padj = reported$p.adjust)
    }
    row <- match(term, stats$pathway)
    groups$ranking_size <- nrow(fit$genelist)
    groups$NES <- stats$NES[row]
    groups$p_value <- stats$pval[row]
    groups$p_adjust <- stats$padj[row]
  }
  groups
}

contextPathwayIds <- function(fit, genes, method) {
  ids <- unique(genes$gene_id)
  groups <- unique(genes$group)
  role <- if (method == "ORA") "foreground" else "ranked"
  mapping <- attr(fit, "id_mapping", exact = TRUE)
  if (is.null(mapping)) mapping <- fit$id_mapping
  if (is.data.frame(mapping)) {
    if (is.null(mapping$group)) mapping$group <- "all"
    if (is.null(mapping$role)) mapping$role <- role
    rows <- mapping$gene_id %in% ids & (mapping$group %in% groups | mapping$role == "background")
    return(mapping[rows, , drop = FALSE])
  }
  audit <- fit$row_audit
  if (!is.data.frame(audit)) audit <- fit$inputs$rankings$audit
  if (is.data.frame(audit)) {
    audit <- audit[audit$group %in% groups & audit$gene_id %in% ids, , drop = FALSE]
    if (is.null(audit$input_id)) audit$input_id <- audit$gene_id
    audit$role <- rep(role, nrow(audit))
    return(audit)
  }
  collect <- function(table, group, role) {
    if (!is.data.frame(table)) return(NULL)
    table <- table[table$input_id %in% ids, , drop = FALSE]
    table$group <- rep(group, nrow(table))
    table$gene_id <- table$input_id
    table$role <- rep(role, nrow(table))
    table
  }
  rows <- lapply(groups, function(group) {
    qc <- fit$diagnostics[[group]]
    dplyr::bind_rows(collect(qc$input_audit, group, role),
                     collect(qc$background_audit, group, "background"))
  })
  dplyr::bind_rows(rows)
}

contextPathwaySpecies <- function(organism) {
  if (length(organism) != 1L || is.na(organism)) return(NULL)
  organism <- tolower(trimws(sub(" \\(custom\\)$", "", organism)))
  if (!nzchar(organism) || organism == "custom") return(NULL)
  if (organism %in% c("human", "homo sapiens", "hsapiens", "hs", "hg", "hsa")) return("human")
  if (organism %in% c("mouse", "mus musculus", "mmusculus", "mm")) return("mouse")
  "other"
}
