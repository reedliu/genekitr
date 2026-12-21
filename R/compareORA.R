#' Compare ORA results across groups
#'
#' Test selected genes in each group and inspect which genes contribute to each pathway.
#' @param gene_lists Named list of foreground gene ID vectors, one per group
#'   or analysis configuration. Use identifiers in a common namespace.
#' @param universe Experimental universe of genes eligible for selection.
#'   Supply one vector shared by all groups or a named list of vectors
#'   corresponding to \code{gene_lists}.
#' @param geneset Two-column term and gene table, or a collection with the
#'   table in \code{$geneset}.
#' @param min_gset_size,max_gset_size Inclusive size bounds after intersecting
#'   each term with the effective background.
#' @param ora_background Use the overlap with the annotation (\code{"annotated"})
#'   or the entire supplied universe (\code{"supplied"}).
#' @param adjust_scope Apply Benjamini--Hochberg correction to all eligible
#'   terms within each group (\code{"per_group"}) or across all tested
#'   group and term combinations (\code{"all_groups"}).
#' @param fdr_cutoff Threshold for the \code{significant} column.
#' @param reference Optional name of a group for descriptive comparisons.
#'
#' @return A list. \code{results} gives one row per group and term with overlap, test
#'   status and adjusted P value. \code{contributors} lists the overlapping genes. With
#'   \code{reference}, \code{comparison} summarizes changes in contributing genes and
#'   significance across groups.
#' @details Each group uses a one-sided hypergeometric test with unique
#'   foreground IDs. All size-eligible terms enter adjustment, including
#'   terms with zero overlaps. Groups with invalid foreground IDs or IDs
#'   outside the supplied universe retain their diagnostics and have missing
#'   statistics. A comparison describes differences in term calls and
#'   contributing genes and indicates whether the groups share an effective
#'   background. Formal group differences require a direct group-level test.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#compareora}{Online function guide}
#' @export
#' @examples
#' gs <- data.frame(term = c("T1", "T1", "T2"), gene = c("A", "B", "C"))
#' x <- compareORA(list(NK = c("A", "B"), T = "C"), c("A", "B", "C"),
#'                 gs, min_gset_size = 1, reference = "T")
#' x$results
#' x$comparison
compareORA <- function(gene_lists, universe, geneset, min_gset_size = 10,
                       max_gset_size = 500,
                       ora_background = c("annotated", "supplied"),
                       adjust_scope = c("per_group", "all_groups"),
                       fdr_cutoff = 0.05, reference = NULL) {
  ora_background <- match.arg(ora_background)
  adjust_scope <- match.arg(adjust_scope)
  groups <- names(gene_lists)
  if (!is.list(gene_lists) || is.data.frame(gene_lists) || !length(gene_lists) ||
      is.null(groups) || anyNA(groups) || any(!nzchar(trimws(groups))) ||
      anyDuplicated(groups)) {
    stop("'gene_lists' must be a nonempty list with distinct group names.", call. = FALSE)
  }
  if (is.null(universe) || !length(universe)) {
    stop("Supply the experimental universe.", call. = FALSE)
  }
  grouped <- is.list(universe)
  if (grouped && (is.data.frame(universe) || anyDuplicated(names(universe)) ||
                  !setequal(names(universe), groups) ||
                  any(vapply(universe, is.null, logical(1L))))) {
    stop("A universe list needs one identifier vector for each named group.", call. = FALSE)
  }
  if (!is.numeric(fdr_cutoff) || is.complex(fdr_cutoff) ||
      length(fdr_cutoff) != 1L || !is.finite(fdr_cutoff) ||
      fdr_cutoff < 0 || fdr_cutoff > 1) {
    stop("'fdr_cutoff' must be between zero and one.", call. = FALSE)
  }
  if (!is.null(reference) &&
      (!is.character(reference) || length(reference) != 1L || !reference %in% groups)) {
    stop("'reference' must name a group in 'gene_lists'.", call. = FALSE)
  }
  if (is.null(geneset)) stop("Supply a term and gene table.", call. = FALSE)
  universes <- if (grouped) universe[groups] else rep(list(universe), length(groups))
  qc <- Map(function(genes, bg) {
    checkEnrich(genes, method = "ORA", universe = bg, geneset = geneset,
                     min_gset_size = min_gset_size, max_gset_size = max_gset_size,
                     ora_background = ora_background)
  }, gene_lists, universes)
  background_error <- c("missing_background_id", "invalid_geneset_row")
  if (!grouped) background_error <- c(background_error, "empty_background")
  for (i in seq_along(qc)) {
    bad <- qc[[i]]$issues$code %in% background_error
    if (any(bad)) {
      stop(paste(groups[i], paste(qc[[i]]$issues$message[bad], collapse = " ")),
           call. = FALSE)
    }
  }

  gs <- if (is.data.frame(geneset)) geneset else geneset$geneset
  membership <- split(as.character(gs[[2L]]),
                      factor(gs[[1L]], levels = qc[[1L]]$term_coverage$term_id))
  backgrounds <- stats::setNames(vector("list", length(groups)), groups)
  results <- inputs <- overlaps <- vector("list", length(groups))
  for (i in seq_along(groups)) {
    bg <- qc[[i]]$background_audit
    included <- if (ora_background == "annotated") bg$in_geneset else rep(TRUE, nrow(bg))
    background <- unique(bg$input_id[included])
    backgrounds[[i]] <- background
    terms <- qc[[i]]$term_coverage
    eligible <- terms$eligible_size
    audit <- qc[[i]]$input_audit
    foreground <- intersect(audit$input_id[audit$valid_id], background)
    invalid <- any(qc[[i]]$issues$code %in% c("missing_id", "foreground_outside_background"))
    group_status <- if (invalid) "invalid_input" else
      if (!length(foreground)) "empty_foreground" else
      if (!any(eligible)) "no_eligible_terms" else "tested"
    overlap <- lapply(membership, intersect, y = foreground)
    tested <- eligible & group_status == "tested"
    raw_p <- rep(NA_real_, nrow(terms))
    raw_p[tested] <- stats::phyper(
      lengths(overlap)[tested] - 1L, terms$tested_size[tested],
      length(background) - terms$tested_size[tested], length(foreground), lower.tail = FALSE
    )
    status <- rep("outside_size", nrow(terms))
    status[eligible] <- group_status
    adjusted <- raw_p
    if (adjust_scope == "per_group") adjusted[tested] <- stats::p.adjust(raw_p[tested], "BH")
    results[[i]] <- data.frame(
      group = rep(groups[i], nrow(terms)), term_id = terms$term_id,
      status = status, background_size = rep(length(background), nrow(terms)),
      term_size = terms$tested_size, foreground_size = rep(length(foreground), nrow(terms)),
      overlap = ifelse(tested, lengths(overlap), NA_integer_), p_value = raw_p,
      p_adjust = adjusted, stringsAsFactors = FALSE
    )
    inputs[[i]] <- data.frame(group = groups[i], status = group_status,
                              input_rows = nrow(audit), background_size = length(background),
                              foreground_size = length(foreground),
                              excluded_unique_ids = length(setdiff(audit$input_id[audit$valid_id],
                                                                    foreground)),
                              tested_terms = sum(tested))
    overlaps[[i]] <- overlap[tested]
  }
  result <- do.call(rbind, results)
  if (adjust_scope == "all_groups") {
    tested_rows <- result$status == "tested"
    result$p_adjust[tested_rows] <- stats::p.adjust(result$p_value[tested_rows], "BH")
  }
  result$significant <- result$p_adjust <= fdr_cutoff
  contributors <- do.call(rbind, lapply(seq_along(groups), function(i) {
    n <- lengths(overlaps[[i]])
    data.frame(group = rep(groups[i], sum(n)), term_id = rep(names(n), n),
               gene_id = as.character(unlist(overlaps[[i]], use.names = FALSE)))
  }))
  comparison <- NULL
  if (!is.null(reference)) {
    ref <- result[result$group == reference, ]
    comparison <- do.call(rbind, lapply(setdiff(groups, reference), function(group) {
      other <- result[result$group == group, ]
      check <- ref$status == "tested" & other$status == "tested"
      status <- rep("not_comparable", nrow(ref))
      status[check] <- ifelse(ref$significant[check] == other$significant[check],
                              ifelse(ref$significant[check], "both_significant", "neither_significant"),
                              ifelse(other$significant[check], "gained", "lost"))
      a <- overlaps[[match(reference, groups)]][ref$term_id[check]]
      b <- overlaps[[match(group, groups)]][ref$term_id[check]]
      shared <- rep(NA_integer_, nrow(ref))
      shared[check] <- as.integer(lengths(Map(intersect, a, b)))
      data.frame(group = other$group, reference = rep(reference, nrow(ref)), term_id = ref$term_id,
                 status = status,
                 same_background = rep(setequal(backgrounds[[reference]], backgrounds[[group]]),
                                       nrow(ref)),
                 reference_p_adjust = ref$p_adjust,
                 group_p_adjust = other$p_adjust, shared_genes = shared,
                 added_genes = other$overlap - shared, lost_genes = ref$overlap - shared)
    }))
  }
  list(results = result, groups = do.call(rbind, inputs), contributors = contributors,
       comparison = comparison, diagnostics = qc,
       background = if (grouped) backgrounds else backgrounds[[1L]],
       inputs = list(gene_lists = gene_lists, universe = universe, geneset = geneset,
                     min_gset_size = min_gset_size, max_gset_size = max_gset_size,
                     ora_background = ora_background, adjust_scope = adjust_scope,
                     fdr_cutoff = fdr_cutoff, reference = reference),
       metadata = list(r_version = as.character(getRversion())))
}
