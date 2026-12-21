#' Group related enrichment results and trace their supporting genes
#'
#' @param x A result from \code{\link{genORA}()} or \code{\link{genGSEA}()}, or its enrichment table.
#' @param threshold Minimum pairwise similarity above zero and at most one.
#'   Defaults to 0.3 for GO and 0.5 for other collections.
#' @param geneset Optional original collection for a table without membership
#'   metadata. Supply a geneset object, a named list of member vectors,
#'   a two-column term and gene data frame, or a local GMT file.
#' @param org Optional organism for GO tables without organism metadata.
#' @param protect For GO only, set TRUE to protect specific terms in the full result.
#'   A term may be represented only by a more specific descendant connected
#'   by is-a edges with exactly the same nonempty observed hits. Supply
#'   geneID for ORA or core_enriched_geneID for GSEA in one ID namespace.
#'   This can retain most rows. Inspect proposed_representative and decision
#'   in the map. Rows are ordered by qvalue (p.adjust if missing), raw
#'   pvalue when available, GO ID and Cluster. The map retains input order.
#' @return A subset in input order by default, retaining the GSEA list when supplied.
#'   The \code{enrich_map} attribute contains the original rows, representative
#'   ID and row, similarity and \code{extra_hits} absent from that representative.
#'   The \code{simplify_settings} attribute records the method and threshold.
#' @details GO IDs use \code{\link{simplifyGO}()} with Resnik similarity within each
#'   ontology. Other terms need full memberships and slash-separated
#'   \code{geneID} (ORA) or \code{core_enriched_geneID} (GSEA) in the same
#'   namespace. Compare terms in one collection at a time. Complete linkage
#'   requires both membership and hit Jaccard similarities to reach the cutoff
#'   and at least three shared hits. The lowest adjusted P wins, breaking ties
#'   by raw P and then ID. Clusters and NES signs stay separate. Non-GO name
#'   suffixes UP and DN or DOWN and KEGG MEDICUS reference or pathogen labels
#'   are also separated. These label checks cannot resolve all biological contexts.
#'   A representative retains its own statistics. Inspect the map before
#'   interpreting a group. Repeat threshold comparisons from the original result.
#'   With protect = TRUE the map records the original proposal and the final
#'   decision. keep_direction retains a term when its proposed replacement is
#'   not an is-a descendant. keep_hits means the observed hits differ. Similarity
#'   is NA for restored terms. same_hits_descendant marks an accepted merge.
#'   Full-table gene retention does not extend to a truncated plot or guarantee
#'   that two biological functions are equivalent.
#'   For GO, install GO.db, DBI, RSQLite and the matching organism annotation
#'   package for Resnik. If an organism database is unavailable, use
#'   \code{\link{simplifyGO}(x, sim_method = "Wang")} on a GO enrichment table
#'   instead. Save the intact output with \code{saveRDS()} to preserve the map.
#'   On a GSEA list, the reduced table is \code{result$gsea_df}. Retrieve
#'   \code{attr(result, "enrich_map")} from the list itself.
#'   \code{representative_row} indexes the original input table.
#' @seealso \code{\link{viewGO}} to inspect grouped GO terms,
#'   \code{\link{simplifyGO}} to choose the GO similarity method.
#'   \href{https://github.com/reedliu/genekitr/blob/v2.0.0/docs/v2/ENRICHMENT.md#simplify-ora-and-gsea-results}{V2 walkthrough}
#' @examples
#' sets <- list(A = letters[1:5], B = letters[1:6])
#' tab <- data.frame(ID = c("A", "B"), p.adjust = c(.01, .02),
#'                   geneID = c("a/b/c", "a/b/c/d"))
#' short <- simplifyEnrich(tab, geneset = sets)
#' attr(short, "enrich_map")$extra_hits
#'
#' # Illustrative hit IDs and adjusted P values
#' if (all(vapply(c("GO.db", "org.Hs.eg.db", "DBI", "RSQLite"),
#'                requireNamespace, logical(1), quietly = TRUE))) {
#'   go <- data.frame(
#'     ID = c("GO:0034340", "GO:0034341"),
#'     p.adjust = c(0.001, 0.003),
#'     geneID = c("A/B/C", "A/B/D")
#'   )
#'   short <- simplifyEnrich(go, org = "human")
#'   v <- viewGO(short)
#'   viewGO(v, "GO:0034341")
#'   viewGO(v, "interferon")
#'   safe <- simplifyEnrich(go, org = "human", protect = TRUE)
#'   m <- attr(safe, "enrich_map")
#'   m[, c("ID", "proposed_representative", "representative", "decision")]
#' }
#' @export
simplifyEnrich <- function(x, threshold = NULL, geneset = NULL, org = NULL,
                           protect = FALSE) {
  if (!is.logical(protect) || length(protect) != 1L || is.na(protect))
    stop("Use TRUE or FALSE for protect.")
  wrapped <- is.list(x) && !is.data.frame(x) && is.data.frame(x[["gsea_df"]])
  tab <- if (wrapped) x[["gsea_df"]] else x
  if (!is.data.frame(tab)) stop("Supply a genORA or genGSEA result.")
  n <- nrow(tab)
  if (!n) return(x)
  if (!is.null(attr(x, "enrich_map", exact = TRUE)))
    stop("Start from the original enrichment result to keep all terms.")
  id <- as.character(if ("ID" %in% names(tab)) tab[["ID"]] else tab[[1L]])
  if (anyNA(id) || any(!nzchar(id))) stop("Missing term ID.")
  go <- grepl("^GO:[0-9]{7}$", id)
  if (any(go) && !all(go)) stop("Separate GO and non-GO results before grouping.")
  go <- all(go)
  if (protect && !go) stop("protect requires GO terms.")
  if (is.null(threshold)) threshold <- if (go) .3 else .5
  if (!is.numeric(threshold) || length(threshold) != 1L || !is.finite(threshold) ||
      threshold <= 0 || threshold > 1) stop("Use a threshold in (0, 1].")
  group <- if ("Cluster" %in% names(tab)) as.character(tab[["Cluster"]]) else rep("all", n)
  if (anyNA(group) || anyDuplicated(data.frame(group, id)))
    stop("Supply a unique term ID per Cluster and no missing groups.")
  gsea <- wrapped || any(c("NES", "core_enriched_geneID") %in% names(tab))
  if (gsea && (!is.numeric(tab[["NES"]]) || any(!is.finite(tab[["NES"]]))))
    stop("GSEA requires a finite NES for every term.")
  direction <- if (gsea) sign(tab[["NES"]]) else rep(0, n)
  block <- interaction(group, direction, drop = TRUE)
  field <- if (gsea) "core_enriched_geneID" else "geneID"
  raw <- tab[[field]]
  hits <- if (!is.null(raw)) {
    if (anyNA(raw)) stop("Missing values in ", field, ".")
    lapply(strsplit(as.character(raw), "/", fixed = TRUE), function(z) unique(z[nzchar(z)]))
  }
  if (go) {
    input <- tab
    input$Cluster <- as.integer(block)
    if (is.null(org)) org <- attr(x, "enrichment_provenance", exact = TRUE)$organism
    idx <- seq_len(n)
    if (protect) {
      if (is.null(hits) || any(!lengths(hits)) ||
          any(!nzchar(trimws(unlist(hits, use.names = FALSE)))))
        stop("Supply nonempty ", field, " hits for each GO term.")
      p <- tab[["pvalue"]]
      if (is.null(p)) p <- rep(1, n)
      if (!is.numeric(p) || any(!is.finite(p) | p < 0 | p > 1))
        stop("Use finite pvalue values between 0 and 1.")
      idx <- order(-goScores(tab), p, id, group, method = "radix")
      input <- input[idx, , drop = FALSE]
    }
    short <- simplifyGO(input, org = org, threshold = threshold)
    gm <- attr(short, "go_map")
    if (protect) {
      gm <- gm[order(idx), , drop = FALSE]
      gm$row <- seq_len(n)
      rownames(gm) <- NULL
    }
    gm$Cluster <- group
    parent <- seq_len(n)
    for (i in split(parent, block)) parent[i] <- i[match(gm$parent[i], id[i])]
    settings <- attr(short, "go_settings")
    if (protect) {
      gm <- protectGOMap(gm, parent, hits)
      parent[gm$go == gm$parent] <- which(gm$go == gm$parent)
      settings$protect <- TRUE
    }
    score <- gm$similarity
  } else {
    if (is.null(hits)) stop("Missing ", field, " in the enrichment table.")
    sets <- enrichFullSets(x, wrapped, geneset, id)
    valid <- mapply(function(h, s) all(h %in% s), hits, sets)
    if (!all(valid)) stop("Hits outside the supplied membership for ", id[which(!valid)[1]],
                          ". Check gene identifiers and collection version.")
    adj <- tab[["p.adjust"]]
    p <- tab[["pvalue"]]
    if (is.null(p)) p <- adj
    for (v in list(adj, p)) {
      if (!is.numeric(v) || any(!is.finite(v) | v < 0 | v > 1))
        stop("Supply a valid p.adjust and, if present, pvalue for each row.")
    }
    label <- tab[["Description"]]
    if (is.null(label)) label <- id
    label <- as.character(label)
    label[is.na(label)] <- id[is.na(label)]
    stratum <- interaction(block, enrichContext(label, id), drop = TRUE)
    parent <- seq_len(n)
    score <- rep(1, n)
    for (i in split(parent, stratum)) {
      i <- i[order(id[i])]
      if (length(i) < 2L) next
      z <- enrichOverlap(sets[i], hits[i], threshold, adj[i], p[i])
      parent[i] <- i[z$parent]
      score[i] <- z$score
    }
    settings <- list(method = "Jaccard", threshold = threshold, min_shared = 3L)
  }
  keep <- which(parent == seq_len(n))
  if (protect) keep <- idx[idx %in% keep]
  out <- tab[keep, , drop = FALSE]
  if (go) {
    attr(out, "go_map") <- gm
    attr(out, "go_settings") <- settings
  }
  if (wrapped) {
    x$gsea_df <- out
    out <- x
  }
  map <- as.data.frame(tab)
  map$representative <- id[parent]
  map$representative_row <- parent
  map$similarity <- score
  if (protect) {
    map$proposed_representative <- gm$proposed_representative
    map$decision <- gm$decision
  }
  map$extra_hits <- if (is.null(hits)) NA_character_ else
    vapply(seq_len(n), function(i) paste(setdiff(hits[[i]], hits[[parent[i]]]), collapse = "/"), "")
  attr(out, "enrich_map") <- map
  attr(out, "simplify_settings") <- settings
  out
}

enrichFullSets <- function(x, wrapped, geneset, id) {
  if (is.null(geneset)) {
    geneset <- if (wrapped) x[["geneset"]] else attr(x, "ora_membership", exact = TRUE)$pathways
  }
  if (is.null(geneset))
    stop("Full membership is missing. Supply geneset = the original collection or GMT path.")
  if (is.character(geneset) && length(geneset) == 1L) {
    if (!file.exists(geneset) || dir.exists(geneset)) stop("Supply a local GMT file.")
    lines <- readLines(geneset, warn = FALSE)
    parts <- strsplit(lines[nzchar(lines)], "\t", fixed = TRUE)
    if (!length(parts) || any(lengths(parts) < 3L)) stop("Invalid GMT row.")
    geneset <- stats::setNames(lapply(parts, function(z) z[-(1:2)]),
                               vapply(parts, function(z) z[1], ""))
  }
  if (is.list(geneset) && !is.data.frame(geneset) && is.data.frame(geneset[["geneset"]]))
    geneset <- geneset[["geneset"]]
  if (is.data.frame(geneset))
    geneset <- enrichmentPathways(list(geneset = geneset))$pathways
  keys <- names(geneset)
  if (!is.list(geneset) || is.null(keys) || anyNA(keys) || any(!nzchar(keys)) ||
      anyDuplicated(keys)) stop("Supply unique names for all gene sets.")
  missing <- setdiff(id, keys)
  if (length(missing)) stop("Missing full membership for ", missing[1], ".")
  lapply(geneset[id], function(s) {
    if (!is.atomic(s) || !length(s) || anyNA(s) || any(!nzchar(s)))
      stop("Invalid or empty gene set.")
    unique(as.character(s))
  })
}

enrichContext <- function(label, id) {
  # MSigDB names can be stored as either IDs or descriptions.
  label <- toupper(label)
  other <- toupper(id)
  use <- grepl("^KEGG_MEDICUS_|_(UP|DN|DOWN)$", other)
  label[use] <- other[use]
  context <- rep("other", length(id))
  context[grepl("_UP$", label)] <- "up"
  context[grepl("_(DN|DOWN)$", label)] <- "down"
  med <- startsWith(label, "KEGG_MEDICUS_")
  context[med] <- paste0("unknown_", id[med])
  context[startsWith(label, "KEGG_MEDICUS_REFERENCE_")] <- "reference"
  pat <- startsWith(label, "KEGG_MEDICUS_PATHOGEN_")
  context[pat] <- sub("^KEGG_MEDICUS_PATHOGEN_([^_]+).*", "pathogen_\\1", label[pat])
  context
}

enrichOverlap <- function(sets, hits, threshold, adj, p) {
  # Use sparse hit intersections to avoid allocating a dense matrix across
  # unrelated pathways. Only qualifying edges can enter a complete-linkage group.
  n <- length(hits)
  parent <- seq_len(n)
  score <- rep(1, n)
  genes <- unlist(hits, use.names = FALSE)
  if (!length(genes)) return(list(parent = parent, score = score))
  m <- Matrix::sparseMatrix(i = rep.int(parent, lengths(hits)),
                            j = match(genes, unique(genes)), x = 1,
                            dims = c(n, length(unique(genes))))
  pairs <- Matrix::summary(Matrix::tcrossprod(m))
  pairs <- pairs[pairs$i != pairs$j & pairs$x >= 3, , drop = FALSE]
  i <- pairs$i
  j <- pairs$j
  h <- pairs$x / (lengths(hits)[i] + lengths(hits)[j] - pairs$x)
  ok <- which(h >= threshold)
  if (!length(ok)) return(list(parent = parent, score = score))
  i <- i[ok]
  j <- j[ok]
  shared <- vapply(seq_along(i), function(k) length(intersect(sets[[i[k]]], sets[[j[k]]])), 0L)
  sim <- pmin(h[ok], shared / (lengths(sets)[i] + lengths(sets)[j] - shared))
  ok <- which(sim >= threshold)
  if (!length(ok)) return(list(parent = parent, score = score))
  mat <- Matrix::sparseMatrix(i = i[ok], j = j[ok], x = sim[ok],
                              dims = c(n, n), symmetric = TRUE)
  graph <- igraph::graph_from_adjacency_matrix(mat, mode = "undirected", weighted = TRUE)
  components <- igraph::components(graph)$membership
  for (ix in split(parent, components)) {
    if (length(ix) < 2L) next
    block <- as.matrix(mat[ix, ix, drop = FALSE])
    diag(block) <- 1
    cl <- stats::cutree(stats::hclust(stats::as.dist(1 - block), method = "complete"),
                        h = 1 - threshold)
    for (k in split(seq_along(ix), cl)) {
      rows <- ix[k]
      best <- order(adj[rows], p[rows], rows)[1L]
      parent[rows] <- rows[best]
      score[rows] <- block[k, k[best]]
    }
  }
  list(parent = parent, score = score)
}

# Only permit replacement along pure is-a paths. Other GO edges can connect
# processes with distinct roles even if their observed genes coincide.
protectGOMap <- function(gm, parent, hits) {
  gm$proposed_representative <- gm$parent
  gm$decision <- gm$status
  for (ont in unique(stats::na.omit(gm$ontology))) {
    rows <- which(gm$ontology == ont & gm$go != gm$parent)
    if (!length(rows)) next
    g <- goGraph(ont)
    for (i in split(rows, parent[rows])) {
      ref <- parent[i[1L]]
      node <- match(gm$go[ref], g$id)
      seen <- integer()
      while (length(node)) {
        e <- unlist(g$parent[node], use.names = FALSE)
        node <- setdiff(g$links$parent[e[g$links$type[e] == "isa"]], seen)
        seen <- c(seen, node)
      }
      specific <- gm$go[i] %in% g$id[seen]
      equal <- vapply(hits[i], setequal, logical(1), y = hits[[ref]])
      gm$decision[i] <- ifelse(!specific, "keep_direction",
                               ifelse(equal, "same_hits_descendant", "keep_hits"))
      restore <- i[!specific | !equal]
      gm$parent[restore] <- gm$go[restore]
      gm$status[restore] <- "kept"
      # The proposed pair score no longer describes the final mapping.
      gm$similarity[restore] <- NA_real_
    }
  }
  gm
}
