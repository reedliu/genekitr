enrichmentPathways <- function(geneset, population = NULL) {
  members <- geneset$geneset
  if (!is.data.frame(members) || ncol(members) < 2L) {
    stop("Supply a gene-set collection with a two-column membership table.", call. = FALSE)
  }
  terms <- as.character(members[[1L]])
  genes <- as.character(members[[2L]])
  valid <- !is.na(terms) & nzchar(terms) & !is.na(genes) & nzchar(genes)
  if (!is.null(population)) valid <- valid & genes %in% population
  list(pathways = lapply(split(genes[valid], terms[valid]), unique),
       annotated = unique(genes[valid]))
}

# Membership vectors have already been de-duplicated by enrichmentPathways.
# Match the population once, preserving pathway order, gene order and empty sets.
restrictPathways <- function(paths, population) {
  if (!length(paths)) return(paths)
  if (is.null(population)) return(lapply(paths, intersect, y = NULL))
  ids <- unlist(paths, use.names = FALSE)
  keep <- ids %in% population
  if (all(keep)) return(paths)
  owner <- rep.int(seq_along(paths), lengths(paths))[keep]
  index <- structure(owner, levels = as.character(seq_along(paths)), class = "factor")
  stats::setNames(split(ids[keep], index), names(paths))
}

enrichmentDescriptions <- function(ids, term_names) {
  if (is.null(term_names) || all(is.na(term_names))) return(ids)
  out <- as.character(term_names[[2L]][match(ids, term_names[[1L]])])
  out[is.na(out)] <- ids[is.na(out)]
  out
}

enrichmentQvalues <- function(p) {
  out <- rep(NA_real_, length(p))
  ok <- is.finite(p) & p >= 0 & p <= 1
  if (!any(ok)) return(out)
  observed <- p[ok]
  if (all(observed == 1) || all(observed == 0)) {
    out[ok] <- observed
    return(out)
  }
  fit <- tryCatch(qvalue::qvalue(observed), error = function(e) NULL)
  if (is.null(fit)) {
    fit <- tryCatch(qvalue::qvalue(observed, lambda = 0.05, pi0.method = "bootstrap"),
                    error = function(e) NULL)
  }
  if (!is.null(fit)) out[ok] <- fit$qvalues
  out
}

runORA <- function(genes, pathways, background, term_names, padj_method, p_cutoff, q_cutoff) {
  foreground <- intersect(genes, background)
  n <- length(foreground)
  N <- length(background)
  overlap <- if (n) restrictPathways(pathways, foreground) else list()
  hits <- lengths(overlap)
  tested <- which(hits > 0L)
  ids <- as.character(names(pathways)[tested])
  M <- unname(lengths(pathways)[tested])
  k <- unname(hits[tested])
  p <- stats::phyper(k - 1L, M, N - M, n, lower.tail = FALSE)
  padj <- stats::p.adjust(p, method = padj_method)
  q <- enrichmentQvalues(p)
  expected <- M * n / N
  variance <- expected * (N - n) * (N - M) / N / (N - 1)
  result <- data.frame(ID = ids, Description = enrichmentDescriptions(ids, term_names),
                       GeneRatio = k / n, BgRatio = paste(M, N, sep = "/", recycle0 = TRUE),
                       RichFactor = k / M, FoldEnrich = (k / n) / (M / N),
                       zScore = (k - expected) / sqrt(variance),
                       pvalue = p, p.adjust = padj, qvalue = q,
                       geneID = vapply(overlap[tested], paste, collapse = "/", FUN.VALUE = ""),
                       Count = k, row.names = ids, stringsAsFactors = FALSE)
  keep <- result$pvalue <= p_cutoff & result$p.adjust <= p_cutoff
  n_pass_p <- sum(keep, na.rm = TRUE)
  if (any(keep) && !anyNA(result$qvalue[keep])) keep <- keep & result$qvalue <= q_cutoff
  rows <- which(keep)
  status <- if (length(rows)) "reported" else if (!n) "no_ids_in_background" else
    if (!length(pathways)) "no_size_eligible_sets" else if (!length(tested)) "no_eligible_term_overlap" else
    if (!n_pass_p) "p_filtered" else "q_filtered"
  list(table = result[rows[order(result$pvalue[rows])], , drop = FALSE],
       n_used = n, n_tested = length(tested), n_pass_p = n_pass_p, status = status)
}

gseaResultTable <- function(fit, ranks, term_names, q, padj) {
  # fgsea returns negative leading edges in reverse rank order.
  n <- length(ranks)
  edges <- fit$leadingEdge
  positions <- match(unlist(edges, use.names = FALSE), names(ranks))
  edge_positions <- split(positions, rep(seq_along(edges), lengths(edges)))
  rank <- integer(length(edges))
  core <- rep("", length(edges))
  for (i in names(edge_positions)) {
    j <- as.integer(i)
    position <- sort(edge_positions[[i]])
    rank[j] <- if (fit$ES[j] >= 0) max(position) else n - min(position) + 2L
    core[j] <- paste(names(ranks)[position], collapse = "/")
  }
  counts <- lengths(edges)
  tags <- counts / fit$size
  fraction <- rank / n
  signal <- tags * (1 - fraction) * n / (n - fit$size)
  data.frame(ID = fit$pathway, Description = enrichmentDescriptions(fit$pathway, term_names),
             setSize = fit$size, enrichmentScore = fit$ES, NES = fit$NES, pvalue = fit$pval,
             p.adjust = padj, qvalue = q, rank = rank,
             leading_edge = paste0("tags=", round(100 * tags), "%, list=",
                                   round(100 * fraction), "%, signal=", round(100 * signal), "%",
                                   recycle0 = TRUE),
             core_enriched_geneID = core, core_enriched_count = counts,
             row.names = fit$pathway, stringsAsFactors = FALSE)
}

# Match to the published member namespace. Older collections may lack metadata.
enrichmentMemberType <- function(declared, members, collection) {
  if (length(declared) == 1L && !is.na(declared)) {
    type <- gsub("[^a-z0-9]", "", tolower(declared))
    if (type %in% c("entrez", "entrezid", "ncbigene", "ncbigeneid")) return("entrezid")
    if (type %in% c("symbol", "genesymbol")) return("symbol")
    if (type %in% c("ensembl", "ensemblid", "ensemblgene", "ensemblgeneid")) return("ensembl")
    if (type %in% c("uniprot", "uniprotkb")) return("uniprot")
  }
  if (all(grepl("^[0-9]+$", members))) return("entrezid")
  if (all(grepl("^ENS[A-Z]*G[0-9]+(?:\\.[0-9]+)?$", members, perl = TRUE))) return("ensembl")
  if (any(collection %in% c("enrichrdb", "bp", "mf", "cc", "covid19"))) return("symbol")
  NULL
}

enrichmentIdContext <- function(geneset, members) {
  if (!length(members)) stop("The gene sets contain no member IDs.", call. = FALSE)
  annotation <- attr(geneset, "annotation", exact = TRUE)
  if (!is.list(annotation)) annotation <- NULL
  organism <- annotation$organism
  if (is.null(organism)) organism <- sub(" \\(custom\\)$", "", geneset$organism)
  target <- enrichmentMemberType(annotation$id_type, members, geneset$type)
  list(members = members, target = target, organism = organism,
       reference = attr(geneset, "enrichment_reference", exact = TRUE),
       id_type = if (is.null(target)) "unspecified" else toupper(target))
}

enrichmentMapIds <- function(input, context) {
  ids <- trimws(as.character(input))
  valid <- !is.na(ids) & nzchar(ids)
  member <- ids %in% context$members
  target <- context$target
  numeric_id <- grepl("^[0-9]+$", ids)
  ensembl_id <- grepl("^ENS[A-Z]*G[0-9]+(?:\\.[0-9]+)?$", ids, perl = TRUE)
  protein_id <- isUniProtAccession(ids)
  stable <- sub("\\.[0-9]+$", "", ids)
  version_match <- identical(target, "ensembl") & valid & ensembl_id & !member & stable %in% context$members
  native <- if (is.null(target)) valid else switch(target,
    entrezid = numeric_id, ensembl = ensembl_id, uniprot = protein_id,
    symbol = !numeric_id & !ensembl_id & !protein_id)
  direct <- valid & (member | native)
  # Alias resolution must not depend on the other IDs in this batch.
  org <- context$organism
  if (identical(target, "symbol") && length(org) == 1L && !is.na(org) &&
      nzchar(org) && org != "custom") direct <- member
  # Preserve a collection's own IDs. Only recheck nonmembers with a
  # documented successor in this collection against the active release.
  if (identical(target, "entrezid") && is.null(context$reference) &&
      any(numeric_id & !member) && length(org) == 1L && !is.na(org) &&
      tolower(org) %in% c("hs", "mm", "human", "mouse", "hsapiens", "mmusculus")) {
    history <- geneHistory(mapEnsOrg(tolower(org)))
    rows <- which(numeric_id & !member)
    current <- history$current[match(ids[rows], history$old)]
    direct[rows[!is.na(current) & current %in% context$members]] <- FALSE
  }
  gene <- replace(ids, !direct, NA_character_)
  gene[version_match] <- stable[version_match]
  status <- ifelse(!valid, "missing_id", ifelse(direct, "direct", "unmapped"))
  status[version_match] <- "mapped"
  annotation <- NULL
  pending <- valid & !direct
  if (!is.null(context$reference)) {
    ref <- context$reference
    at <- match(ids, ref$input_id)
    if (!identical(target, "entrezid") || !identical(attr(ref, "organism"), org) ||
        anyNA(at) || anyDuplicated(ref$input_id) || !all(c("entrezid", "status") %in% names(ref))) {
      stop("The saved mapping does not match the input IDs or species.", call. = FALSE)
    }
    gene <- ref$entrezid[at]
    status <- ref$status[at]
    annotation <- attr(ref, "annotation_version", exact = TRUE)
  } else if (any(pending)) {
    if (length(org) != 1L || is.na(org) || !nzchar(org) || org == "custom") {
      stop("Specify the gene set organism for ID conversion or supply IDs in the member ID type.",
           call. = FALSE)
    }
    keys <- unique(ids[pending])
    mapped <- tryCatch(
      suppressMessages(convertGeneIds(
        keys, target, mapEnsOrg(tolower(org)), unique = identical(target, "ensembl"), keepNA = FALSE,
        hgVersion = "v38", fallback = "none", mouse_reference = NULL,
        entrez_reference = NULL, ensembl_id = NULL, symbol_conflicts = "prioritize",
        alias_policy = "prioritize", configured = TRUE, addinfo = FALSE, summaries = NULL,
        input_type = NULL, allow_unmatched = TRUE, mixed = TRUE
      )),
      error = function(e) stop("Could not convert gene IDs to ", target, " for ", org,
                               ". ", conditionMessage(e), call. = FALSE)
    )
    annotation <- attr(mapped, "annotation_version", exact = TRUE)
    audit <- attr(mapped, "mapping_audit", exact = TRUE)$status
    pairs <- unique(mapped[c("input_id", target)])
    pairs <- pairs[!is.na(pairs[[target]]) & nzchar(pairs[[target]]), , drop = FALSE]
    ambiguous <- pairs$input_id[duplicated(pairs$input_id)]
    if (is.data.frame(audit)) ambiguous <- union(ambiguous, audit$input_id[audit$status == "ambiguous"])
    pairs <- pairs[!pairs$input_id %in% ambiguous, , drop = FALSE]
    gene[pending] <- as.character(pairs[[target]][match(ids[pending], pairs$input_id)])
    status[pending] <- ifelse(ids[pending] %in% ambiguous, "ambiguous",
                             ifelse(is.na(gene[pending]), "unmapped", "mapped"))
  }
  out <- data.frame(input_row_id = seq_along(input), input_id = as.character(input),
                    gene_id = gene, status = status, in_gene_set = gene %in% context$members)
  attr(out, "annotation_version") <- annotation
  out
}

enrichmentSymbols <- function(paths, context) {
  if (is.null(context$reference)) return(get_symbol(paths, context$organism))
  ref <- context$reference
  keep <- !is.na(ref$entrezid) & !is.na(ref$symbol)
  enrichmentInputLabels(paths, data.frame(input_id = ref$symbol[keep], gene_id = ref$entrezid[keep]))
}

enrichmentInputLabels <- function(paths, mapping) {
  by_gene <- split(mapping$input_id, mapping$gene_id)
  vapply(strsplit(paths, "/", fixed = TRUE), function(genes) {
    paste(unique(unlist(by_gene[genes], use.names = FALSE)), collapse = "/")
  }, character(1L))
}

# Fold only documented old/current pairs that coexist in this collection.
# Keep archived mappings and old-only collections in their native namespace.
reconcileEntrezMembers <- function(geneset) {
  members <- geneset$geneset
  if (!is.data.frame(members) || ncol(members) < 2L || !nrow(members) ||
      !is.null(attr(geneset, "enrichment_reference", exact = TRUE))) return(geneset)
  ids <- trimws(as.character(members[[2L]]))
  keys <- unique(ids)
  context <- enrichmentIdContext(geneset, keys)
  org <- context$organism
  if (!identical(context$target, "entrezid") || length(org) != 1L ||
      !tolower(org) %in% c("hs", "mm", "human", "mouse", "hsapiens", "mmusculus") ||
      !is.null(getOption("genekitr.entrez_reference")) ||
      !is.null(getOption("genekitr.entrez_manifest_url"))) return(geneset)
  org <- mapEnsOrg(tolower(org))
  url <- sharedAnnotationURL(org, "v38")
  if (is.null(url)) return(geneset)
  h <- geneHistory(org)
  old <- h$old[h$old %in% keys & h$current %in% keys]
  if (!length(old)) return(geneset)
  checked <- sharedTransId(old, "entrezid", org, TRUE, TRUE, url,
                           FALSE, NULL, "prioritize", "prioritize")
  changes <- attr(checked, "mapping_audit")$history
  if (is.null(changes) || !nrow(changes)) return(geneset)
  index <- match(ids, changes$old)
  ids[!is.na(index)] <- changes$current[index[!is.na(index)]]
  members[[2L]] <- ids
  geneset$geneset <- members[!duplicated(members[1:2]), , drop = FALSE]
  attr(geneset, "member_history") <- changes
  message(nrow(changes), " retired Gene ID(s) consolidated with current gene-set members.")
  geneset
}
