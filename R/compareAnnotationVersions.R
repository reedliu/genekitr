#' Compare enrichment across gene-set releases
#'
#' Keep the input genes and background fixed to see how a change in annotation alters
#' ORA.
#' @param id Foreground gene IDs.
#' @param universe Gene IDs eligible for selection.
#' @param reference,comparison Two-column term and gene tables, or geneset
#'   results containing those tables in \code{$geneset}. Both must use the
#'   same organism, gene ID system and comparable term IDs.
#' @param min_gset_size,max_gset_size Inclusive size limits measured within
#'   the supplied universe.
#' @param fdr_cutoff Significance threshold for BH-adjusted P values.
#' @return A list. Read \code{terms} for statistics and changes in significance per
#'   term. \code{membership_changes} identifies genes added or removed and flags those
#'   in the selected list. \code{summary} counts gained and lost terms.
#' @details Both releases are tested with the same supplied universe and
#'   foreground. One-sided hypergeometric tests include size-eligible
#'   terms with zero overlaps. BH correction is calculated for each full
#'   release and again for the terms eligible in both releases. Terms are
#'   matched by exact ID.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#compareanno}{Online function guide}
#' @export
#' @examples
#' old <- data.frame(term = c("T1", "T2"), gene = c("A", "B"))
#' new <- rbind(old, data.frame(term = "T1", gene = "C"))
#' result <- compareAnno("A", c("A", "B", "C"), old, new,
#'                                     min_gset_size = 1)
#' result$membership_changes
compareAnno <- function(id, universe, reference, comparison,
                                      min_gset_size = 10L, max_gset_size = 500L,
                                      fdr_cutoff = 0.05) {
  valid_size <- function(value) {
    is.numeric(value) && length(value) == 1L && is.finite(value) && value >= 1 &&
      value == floor(value)
  }
  if (!valid_size(min_gset_size) || !valid_size(max_gset_size) ||
      max_gset_size < min_gset_size) {
    stop("Supply positive integer size limits in ascending order.", call. = FALSE)
  }
  if (!is.numeric(fdr_cutoff) || length(fdr_cutoff) != 1L || !is.finite(fdr_cutoff) ||
      fdr_cutoff < 0 || fdr_cutoff > 1) {
    stop("'fdr_cutoff' must be between zero and one.", call. = FALSE)
  }
  ids <- function(values, label) {
    if ((!is.character(values) && !is.numeric(values)) || !is.null(dim(values)) ||
        !length(values) || anyNA(values) || (is.numeric(values) && any(!is.finite(values))) ||
        any(!nzchar(trimws(as.character(values))))) {
      stop("Supply nonempty IDs in '", label, "'.", call. = FALSE)
    }
    unique(as.character(values))
  }
  id <- ids(id, "id")
  universe <- ids(universe, "universe")
  if (length(setdiff(id, universe))) {
    stop("All foreground IDs must belong to 'universe'.", call. = FALSE)
  }

  test <- function(set) {
    table <- if (is.data.frame(set)) set else if (is.list(set)) set$geneset
    if (!is.data.frame(table) || ncol(table) < 2L || !nrow(table)) {
      stop("Each release needs a nonempty term and gene table.", call. = FALSE)
    }
    ids(table[[1L]], "term")
    ids(table[[2L]], "gene")
    members <- lapply(split(as.character(table[[2L]]), as.character(table[[1L]])),
                      intersect, y = universe)
    overlaps <- lapply(members, intersect, y = id)
    n <- lengths(members)
    eligible <- n >= min_gset_size & n <= max_gset_size
    p <- rep(NA_real_, length(n))
    p[eligible] <- stats::phyper(lengths(overlaps)[eligible] - 1L, n[eligible],
      length(universe) - n[eligible], length(id), lower.tail = FALSE)
    adjusted <- rep(NA_real_, length(p))
    adjusted[eligible] <- stats::p.adjust(p[eligible], method = "BH")
    list(members = members,
         results = data.frame(term_id = names(members), size = unname(n),
                              overlap = unname(lengths(overlaps)), p_value = p,
                              p_adjust = adjusted))
  }
  old <- test(reference)
  new <- test(comparison)
  terms <- merge(old$results, new$results, all = TRUE, by = "term_id",
                 suffixes = c("_reference", "_comparison"))
  in_reference <- !is.na(terms$p_value_reference)
  in_comparison <- !is.na(terms$p_value_comparison)
  shared <- in_reference & in_comparison
  terms$tested_in <- ifelse(shared, "both", ifelse(in_reference, "reference",
                              ifelse(in_comparison, "comparison", "neither")))
  terms$p_common_reference <- terms$p_common_comparison <- rep(NA_real_, nrow(terms))
  terms$p_common_reference[shared] <- stats::p.adjust(terms$p_value_reference[shared], "BH")
  terms$p_common_comparison[shared] <- stats::p.adjust(terms$p_value_comparison[shared], "BH")
  terms$significant_reference <- terms$p_adjust_reference <= fdr_cutoff
  terms$significant_comparison <- terms$p_adjust_comparison <= fdr_cutoff
  terms$significant_common_reference <- terms$p_common_reference <= fdr_cutoff
  terms$significant_common_comparison <- terms$p_common_comparison <= fdr_cutoff

  added <- Map(setdiff, new$members[terms$term_id], old$members[terms$term_id])
  removed <- Map(setdiff, old$members[terms$term_id], new$members[terms$term_id])
  changes <- function(entries, direction) {
    genes <- as.character(unlist(entries, use.names = FALSE))
    data.frame(term_id = rep.int(terms$term_id, lengths(entries)), gene_id = genes,
               change = rep(direction, length(genes)), foreground = genes %in% id)
  }
  terms$members_added <- unname(lengths(added))
  terms$members_removed <- unname(lengths(removed))
  terms$contributors_added <- vapply(added, function(x) sum(x %in% id), integer(1L))
  terms$contributors_removed <- vapply(removed, function(x) sum(x %in% id), integer(1L))
  old_sig <- terms$term_id[which(terms$significant_reference)]
  new_sig <- terms$term_id[which(terms$significant_comparison)]
  overlap <- length(intersect(old_sig, new_sig))
  total <- length(union(old_sig, new_sig))
  list(
    terms = terms,
    membership_changes = rbind(changes(added, "added"), changes(removed, "removed")),
    summary = data.frame(tested_reference = sum(in_reference), tested_comparison = sum(in_comparison),
                         tested_both = sum(shared), significant_reference = length(old_sig),
                         significant_comparison = length(new_sig), significant_both = overlap,
                         gained = length(setdiff(new_sig, old_sig)), lost = length(setdiff(old_sig, new_sig)),
                         jaccard = if (total) overlap / total else NA_real_,
                         significant_common_reference = sum(terms$significant_common_reference, na.rm = TRUE),
                         significant_common_comparison = sum(terms$significant_common_comparison, na.rm = TRUE)),
    annotation = list(reference = attr(reference, "annotation", exact = TRUE),
                      comparison = attr(comparison, "annotation", exact = TRUE)),
    parameters = list(foreground_size = length(id), background_size = length(universe),
                      min_gset_size = min_gset_size, max_gset_size = max_gset_size, fdr_cutoff = fdr_cutoff)
  )
}

#' @rdname compareAnno
#' @export
compareAnnotationVersions <- compareAnno
