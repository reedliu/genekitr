#' Browse GO groups and their original terms
#'
#' @param x Original GO ORA or GSEA result, a result from simplifyEnrich(),
#'   or a saved viewGO object. Use one input per analysis.
#' @param term Optional group number, complete GO ID(s) or literal name fragment.
#'   The colon in GO IDs is optional. IDs match exactly in input order.
#' @param org Organism for an original GO table without organism metadata.
#' @return With no query, a list of groups, terms, links and settings.
#'   A query returns a data frame of original terms including their statistics.
#' @details A group is a similarity cluster. Only pure is-a paths define
#'   broader and narrower terms. Links cover all listed ancestors in the
#'   same input Cluster, ontology and NES sign, even across similarity groups.
#'   Steps are shortest path lengths. Group numbers belong to this view.
#'   Pass the intact \code{\link{simplifyEnrich}} result to reuse its grouping
#'   with the same GO.db version. Passing an original enrichment result applies
#'   the default grouping. For \code{\link{simplifyGO}} users, start with
#'   the original table. Only terms present in that input can be found.
#'   The overview prints up to ten groups. Separate counts group members
#'   lacking a pure is-a path to or from their representative. Other GO
#'   relationships may exist. A representative retains its own statistics.
#'   A name fragment searches GO.db names and Description without regard to
#'   case. A GO ID returns every matching cluster. A single row shows the
#'   term's own statistics and up to 12 distinct IDs. Use \code{as.data.frame()}
#'   for all columns including \code{geneID} or \code{core_enriched_geneID}.
#' @aliases print.genekitr_go_view print.genekitr_go_detail
#' @seealso \code{\link{simplifyEnrich}}
#'   \href{https://github.com/reedliu/genekitr/blob/v2.0.0/docs/v2/ENRICHMENT.md#find-a-go-term-after-simplification}{V2 walkthrough}
#' @examples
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
#'   viewGO(v, 1)
#'   viewGO(v, c("GO:0034340", "GO:0034341"))
#'   safe <- simplifyEnrich(go, org = "human", protect = TRUE)
#'   m <- attr(safe, "enrich_map")
#'   m[, c("ID", "proposed_representative", "representative", "decision")]
#' }
#' @export
viewGO <- function(x, term = NULL, org = NULL) {
  if (!inherits(x, "genekitr_go_view")) return(goViewBuild(x, org, term))
  if (is.null(term)) return(x)
  tab <- x$terms
  i <- goViewMatch(term, tab$Group, tab$ID, tab$GO_name, tab[["Description"]])
  goViewDetail(tab, i)
}

goViewMatch <- function(term, group, id, label, description) {
  if (is.numeric(term)) {
    if (length(term) != 1L || !is.finite(term) || !term %in% group)
      stop("Choose a group number from the overview.")
    return(which(group == term))
  }
  if (!is.character(term) || !length(term) || anyNA(term) || any(!nzchar(trimws(term))))
    stop("Supply a GO ID or nonempty name fragment.")
  key <- tolower(trimws(term))
  if (length(key) > 1L || grepl("^go(:|[0-9])", key[1L])) {
    if (!all(grepl("^go:?[0-9]{7}$", key)))
      stop("Use a complete GO ID for each term, e.g. GO:0034341.")
    keys <- sub("^GO:?", "GO:", toupper(key))
    missing <- setdiff(keys, id)
    if (length(missing) && any(keys %in% id))
      message("Absent from the input: ", paste(missing, collapse = ", "))
    return(which(id %in% keys))
  }
  take <- grepl(key, tolower(label), fixed = TRUE)
  if (!is.null(description))
    take <- take | grepl(key, tolower(as.character(description)), fixed = TRUE)
  which(take)
}

goViewDetail <- function(tab, i) {
  ans <- tab[i, , drop = FALSE]
  if (!nrow(ans)) message("No matching term in the input results.")
  if (nrow(ans)) {
    roots <- match(ans$representative, tab$ID)
    attr(ans, "go_reps") <- stats::setNames(tab$GO_name[roots], ans$representative)
  }
  class(ans) <- c("genekitr_go_detail", "data.frame")
  ans
}

#' @export
print.genekitr_go_detail <- function(x, ...) {
  required <- c("ID","GO_name","relation","Group","representative")
  if (nrow(x) == 1L && all(required %in% names(x))) {
    cat(x$GO_name, " (", as.character(x$ID), ")\n", sep = "")
    cat("Group ", x$Group, if ("Cluster" %in% names(x)) paste0(" | Cluster ", x$Cluster),
        " | ", switch(as.character(x$relation),
          representative = "Group representative", narrower = "More specific than the representative",
          broader = "Broader than the representative",
          no_is_a_path = "No is-a path to or from the representative. Other GO links may exist.",
          "GO relationship unknown"), "\n", sep = "")
    if (x$relation != "representative") {
      rid <- as.character(x$representative)
      label <- attr(x, "go_reps", exact = TRUE)[rid]
      cat("Representative  ", if (length(label) && !is.na(label)) paste0(label, " "), rid, "\n", sep = "")
    }
    fields <- intersect(c("p.adjust","qvalue","NES","pvalue"),names(x))
    if (length(fields))
      cat("This term  ", paste(vapply(fields, function(k)
        paste0(k, " = ", format(x[[k]], digits = 5)), ""), collapse = " | "), "\n", sep = "")
    core <- "NES" %in% names(x)
    field <- if (core) "core_enriched_geneID" else "geneID"
    raw <- x[[field]]
    if (!is.null(raw) && !is.na(raw) && nzchar(trimws(raw))) {
      genes <- unique(trimws(strsplit(as.character(raw), "/", fixed = TRUE)[[1L]]))
      genes <- genes[nzchar(genes)]
      if (length(genes)) {
        cat(if (core) "Leading edge" else "Hits", " (", length(genes), ")  ",
            paste(utils::head(genes, 12L), collapse = ", "),
            if (length(genes) > 12L) paste0(" ... full list in $", field), "\n", sep = "")
      } else cat("Gene IDs unavailable in the input.\n")
    } else cat("Gene IDs unavailable in the input.\n")
    return(invisible(x))
  }
  show <- intersect(c("Group", "Cluster", "ID", "GO_name", "relation",
                      "representative", "NES", "p.adjust", "qvalue"), names(x))
  if (!length(show) || !nrow(x)) return(print.data.frame(x, ...))
  cat(nrow(x), "terms. Relation is to the group representative.\n")
  print.data.frame(x[show], row.names = FALSE)
  cat("Use as.data.frame() for all original columns and hit lists.\n")
  invisible(x)
}

#' @export
print.genekitr_go_view <- function(x, ...) {
  g <- x$groups
  cat(nrow(x$terms), "GO terms in", nrow(g), "similarity groups. Showing",
      min(nrow(g), 10L), "groups.\n")
  if (nrow(g)) print(utils::head(g, 10L), row.names = FALSE)
  cat("Statistics apply only to the representative. Members may be broader or narrower.\n",
      "Members include the representative. Separate counts terms with no is-a path to it.\n",
      "Other GO relationships may still exist.\n",
      "Use viewGO(v, 1) for a group or viewGO(v, \"interferon\") to search all terms.\n",
      sep = "")
  invisible(x)
}

goViewBuild <- function(x, org, term = NULL) {
  m <- attr(x, "enrich_map", exact = TRUE)
  if (is.null(m)) {
    if (!is.null(attr(x, "go_map", exact = TRUE)))
      stop("Use the original table or simplifyEnrich() to retain all input rows.")
    tab <- if (is.list(x) && !is.data.frame(x)) x[["gsea_df"]] else x
    if (!is.data.frame(tab) || !nrow(tab)) stop("Supply a nonempty GO result.")
    if (!ncol(tab) || !all(grepl("^GO:[0-9]{7}$",
        if ("ID" %in% names(tab)) tab[["ID"]] else tab[[1L]])))
      stop("Supply GO terms only.")
    x <- simplifyEnrich(x, org = org)
    m <- attr(x, "enrich_map", exact = TRUE)
  }
  short <- if (is.data.frame(x)) x else x[["gsea_df"]]
  gm <- attr(short, "go_map", exact = TRUE)
  if (is.null(gm) || !nrow(m)) stop("Supply GO terms only.")
  settings <- attr(x, "simplify_settings", exact = TRUE)
  dict <- goTerms()
  if (!identical(settings$GO.db, .goIndex$source$version))
    stop("GO.db version changed. Rebuild from the original result.")
  n <- nrow(m)
  id <- gm$go
  ref <- m$representative_row
  kept <- which(ref == seq_len(n))
  cluster <- as.character(gm$Cluster)
  orderID <- as.character(if ("ID" %in% names(short)) short$ID else short[[1L]])
  orderCluster <- if ("Cluster" %in% names(short)) as.character(short$Cluster) else rep("all", nrow(short))
  tag <- function(a, b) paste(a, b, sep = "/")
  index <- kept[match(tag(orderCluster, orderID), tag(cluster[kept], id[kept]))]
  if (anyNA(index) || !identical(sort.int(index, na.last = TRUE), kept) ||
      !identical(unname(id[ref]), unname(m$representative)))
    stop("Incomplete or modified representative table. Rebuild from the original.")
  for (field in intersect(c("pvalue","qvalue","p.adjust","NES","geneID","core_enriched_geneID"), names(m))) {
    if (!identical(unname(short[[field]]), unname(m[[field]][index])))
      stop("Modified representative evidence. Rebuild from the original.")
  }
  grp <- match(ref, index)
  label <- dict$term[match(id, dict$go_id)]
  label[is.na(label)] <- id[is.na(label)]
  nes <- if ("NES" %in% names(m)) sign(m$NES) else rep(0, n)
  rel <- ifelse(ref == seq_len(n), "representative", "no_is_a_path")
  rel[is.na(gm$ontology)] <- "unknown"
  query <- !is.null(term)
  active <- seq_len(n)
  if (query) {
    selected <- goViewMatch(term, grp, id, label, m[["Description"]])
    # The relation only needs paths from a matched term or its representative.
    member <- selected[ref[selected] != selected]
    active <- unique(c(member, ref[member]))
  }
  edges <- list()
  for (rows in split(seq_len(n), list(factor(cluster), gm$ontology, nes), drop = TRUE)) {
    if (!any(rows %in% active)) next
    graph <- goGraph(gm$ontology[rows[1L]])
    nodes <- match(id[rows], graph$id)
    for (i in which(rows %in% active)) {
      a <- rows[i]
      node <- nodes[i]
      seen <- node
      depth <- 0L
      while (length(node)) {
        e <- unlist(graph$parent[node], use.names = FALSE)
        node <- setdiff(graph$links$parent[e[graph$links$type[e] == "isa"]], seen)
        seen <- c(seen, node)
        depth <- depth + 1L
        b <- rows[nodes %in% node]
        if (!length(b)) next
        if (ref[a] %in% b) rel[a] <- "narrower"
        rel[b[ref[b] == a]] <- "broader"
        if (!query) edges[[length(edges)+1L]] <- cbind(child_row = rep(a, length(b)),
                                          ancestor_row = b, steps = rep(depth, length(b)))
      }
    }
  }
  links <- if (length(edges)) as.data.frame(do.call(rbind, edges)) else
    data.frame(child_row = integer(), ancestor_row = integer(), steps = integer())
  links$child <- id[links$child_row]
  links$ancestor <- id[links$ancestor_row]
  # Keep the evidence columns intact, including data with a legacy ID header.
  if (!"ID" %in% names(m)) m$ID <- id
  for (field in intersect(c("Group","GO_name","relation","input_row"), names(m)))
    stop("Rename the input column ", field, " before using viewGO().")
  cols <- intersect(c("Cluster","NES","p.adjust","qvalue","ID","representative"), names(m))
  terms <- data.frame(Group = grp, GO_name = label, relation = rel, input_row = seq_len(n),
                      m[c(cols, setdiff(names(m), cols))], check.names = FALSE)
  if (query) return(goViewDetail(terms, selected))
  groups <- terms[index, c("Group", intersect(c("Cluster","NES"), names(terms)), "ID",
                           "GO_name", intersect(c("p.adjust","qvalue"), names(terms))), drop = FALSE]
  groups$Members <- tabulate(grp, nrow(groups))
  groups$Separate <- tabulate(grp[rel == "no_is_a_path"], nrow(groups))
  structure(list(groups = groups, terms = terms, links = links, settings = settings),
            class = "genekitr_go_view")
}
