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
  if (!n || !length(pathways)) return(NULL)

  overlap <- lapply(pathways, intersect, y = foreground)
  hits <- lengths(overlap)
  tested <- which(hits > 0L)
  if (!length(tested)) return(NULL)
  ids <- names(pathways)[tested]
  M <- unname(lengths(pathways)[tested])
  k <- unname(hits[tested])
  p <- stats::phyper(k - 1L, M, N - M, n, lower.tail = FALSE)
  padj <- stats::p.adjust(p, method = padj_method)
  q <- enrichmentQvalues(p)
  expected <- M * n / N
  variance <- expected * (N - n) * (N - M) / N / (N - 1)
  result <- data.frame(ID = ids, Description = enrichmentDescriptions(ids, term_names),
                       GeneRatio = paste(k, n, sep = "/"), BgRatio = paste(M, N, sep = "/"),
                       RichFactor = k / M, FoldEnrichment = (k / n) / (M / N),
                       zScore = (k - expected) / sqrt(variance),
                       pvalue = p, p.adjust = padj, qvalue = q,
                       geneID = vapply(overlap[tested], paste, collapse = "/", FUN.VALUE = ""),
                       Count = k, row.names = ids, stringsAsFactors = FALSE)
  keep <- result$pvalue <= p_cutoff & result$p.adjust <= p_cutoff
  if (any(keep) && !anyNA(result$qvalue[keep])) keep <- keep & result$qvalue <= q_cutoff
  rows <- which(keep)
  result[rows[order(result$pvalue[rows])], , drop = FALSE]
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
                                   round(100 * fraction), "%, signal=", round(100 * signal), "%"),
             core_enriched_geneID = core, core_enriched_count = counts,
             row.names = fit$pathway, stringsAsFactors = FALSE)
}
