#' Check inputs before enrichment
#'
#' Check IDs, background, ranking and gene-set coverage before running ORA or GSEA.
#' @param gene For GSEA, a named numeric ranking vector in decreasing order.
#'   For ORA, a character or numeric vector of foreground gene identifiers.
#' @param method Either \code{"GSEA"} or \code{"ORA"}.
#' @param universe Optional ORA background, containing genes eligible for
#'   selection in the experiment, in the same identifier namespace as the input.
#' @param geneset Optional two-column data frame of term and gene identifiers,
#'   or a \code{geneset} package collection containing that data frame in
#'   \code{$geneset}. Matching is exact and case-sensitive; map IDs first.
#' @param ranked_scope Whether GSEA ranks contain \code{"all_tested"} genes,
#'   \code{"significant_only"} genes, or have \code{"unknown"} scope.
#'   Scope is declared by the caller, never inferred from list length.
#' @param min_gset_size,max_gset_size Minimum and maximum inclusive gene-set
#'   overlap sizes used to describe term eligibility.
#' @param ora_background For ORA, use the annotated intersection
#'   (\code{"annotated"}) or all IDs in an explicit universe
#'   (\code{"supplied"}).
#'
#' @return A list. Read \code{ready} for whether the checks found any errors, then
#'   \code{issues} for what to fix. \code{input_audit} and \code{background_audit}
#'   identify affected rows. \code{term_coverage} shows how many members are available
#'   per term when gene sets are supplied.
#' @details With gene sets provided, coverage uses unique valid foreground IDs
#'   or finite-ranked IDs. ORA effective background is the intersection of valid
#'   unique background IDs and annotated IDs; without a supplied background,
#'   the annotated union is used for diagnosis and a warning is returned.
#'   Set \code{ora_background = "supplied"} to include unannotated IDs in an
#'   explicit background. Term sizes are computed after intersection with that
#'   effective background (ORA) or usable ranking (GSEA).
#'
#'   A foreground gene outside an explicitly supplied universe is an error.
#'   An unannotated gene is reported separately, not called a failed ID mapping.
#'   Tied ranks and foreground duplicates are reported without resolving them.
#'   Significant-only GSEA ranks trigger a warning; the function cannot detect
#'   unreported upstream selection. No donor-level or cell-type inference is made.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#checkenrich}{Online function guide}
#' @export
#'
#' @examples
#' ranks <- c(A = 3, B = 1, C = -2)
#' gs <- data.frame(term = c("T1", "T1", "T2"), gene = c("A", "B", "C"))
#' qc <- checkEnrich(ranks, geneset = gs, ranked_scope = "all_tested",
#'                        min_gset_size = 1)
#' qc$issues
#' qc$term_coverage
#'
#' ora_qc <- checkEnrich(c("A", "C"), method = "ORA",
#'                           universe = c("A", "B", "C"), geneset = gs,
#'                           min_gset_size = 1)
#' ora_qc$summary
checkEnrich <- function(gene, method = c("GSEA", "ORA"),
                             universe = NULL, geneset = NULL,
                             ranked_scope = c("unknown", "all_tested", "significant_only"),
                             min_gset_size = 10, max_gset_size = 500,
                             ora_background = c("annotated", "supplied")) {
  method <- match.arg(method)
  ranked_scope <- match.arg(ranked_scope)
  ora_background <- match.arg(ora_background)
  if (ora_background == "supplied" &&
      (method != "ORA" || is.null(universe))) {
    stop("'supplied' background requires ORA and an explicit universe.", call. = FALSE)
  }
  valid_bound <- function(x) {
    is.numeric(x) && !is.complex(x) && length(x) == 1L && is.finite(x) && x >= 1 && x == floor(x)
  }
  if (!valid_bound(min_gset_size) || !valid_bound(max_gset_size) ||
      min_gset_size > max_gset_size) {
    stop("Gene-set size bounds must be positive integers with minimum <= maximum.",
         call. = FALSE)
  }
  id_vector <- function(x) {
    (is.character(x) || is.numeric(x)) && is.null(dim(x))
  }
  if (method == "GSEA" && (!is.numeric(gene) || is.complex(gene) || !is.null(dim(gene)))) {
    stop("GSEA requires a named numeric ranking vector. For a selected gene list, use method = 'ORA'.",
         call. = FALSE)
  }
  if (method == "ORA" && !id_vector(gene)) {
    stop("ORA requires a character or numeric identifier vector.", call. = FALSE)
  }
  if (method == "GSEA" && !is.null(universe)) {
    stop("'universe' applies to ORA only; GSEA coverage uses the ranking.", call. = FALSE)
  }
  if (!is.null(universe) && !id_vector(universe)) {
    stop("'universe' must be a character or numeric identifier vector.", call. = FALSE)
  }
  ids <- if (method == "GSEA") names(gene) else as.character(gene)
  if (is.null(ids)) ids <- rep(NA_character_, length(gene))
  valid_ids <- !is.na(ids) & nzchar(trimws(ids))
  duplicated_ids <- valid_ids & (duplicated(ids) | duplicated(ids, fromLast = TRUE))
  padded_ids <- valid_ids & ids != trimws(ids)
  scores <- if (method == "GSEA") as.numeric(gene) else rep(NA_real_, length(gene))
  finite_scores <- if (method == "GSEA") is.finite(scores) else rep(TRUE, length(gene))
  usable <- valid_ids & finite_scores
  tied_scores <- rep(FALSE, length(gene))
  if (method == "GSEA") {
    rows <- which(usable)
    tied_scores[rows] <- duplicated(scores[rows]) | duplicated(scores[rows], fromLast = TRUE)
  }
  input_audit <- data.frame(input_row_id = seq_along(gene), input_id = ids,
                            score = scores, valid_id = valid_ids,
                            duplicated_id = duplicated_ids, padded_id = padded_ids,
                            finite_score = if (method == "GSEA") finite_scores else
                              rep(NA, length(gene)),
                            tied_score = if (method == "GSEA") tied_scores else
                              rep(NA, length(gene)),
                            in_background = rep(NA, length(gene)),
                            in_geneset = rep(NA, length(gene)),
                            stringsAsFactors = FALSE)
  issues <- data.frame(code = character(), severity = character(),
                       n = integer(), message = character(), stringsAsFactors = FALSE)
  add_issue <- function(code, severity, n, message) {
    issues[nrow(issues) + 1L, ] <<- list(code, severity, as.integer(n), message)
  }
  if (!length(gene)) add_issue("empty_input", "error", 0L, "Provide at least one gene.")
  if (any(!valid_ids)) add_issue("missing_id", "error", sum(!valid_ids),
                                "Missing or blank identifiers must be resolved before analysis.")
  if (any(padded_ids)) add_issue("padded_id", "warning", sum(padded_ids),
                                 "Identifiers contain surrounding whitespace; exact matches may fail.")
  if (any(duplicated_ids)) {
    add_issue("duplicate_id", if (method == "GSEA") "error" else "warning",
              sum(duplicated_ids),
              if (method == "GSEA") "Resolve duplicate gene IDs before ranking analysis."
              else "Foreground contains repeated genes; enrichment counts unique genes.")
  }
  if (method == "GSEA") {
    if (any(!finite_scores)) add_issue("nonfinite_score", "error", sum(!finite_scores),
                                      "Ranking scores include NA, NaN or infinite values.")
    values <- scores[usable]
    if (length(values) > 1L && any(diff(values) > 0)) {
      add_issue("unsorted_ranking", "error", length(values),
                "Supply scores sorted in decreasing order.")
    }
    if (length(values) && length(unique(values)) == 1L) {
      add_issue("constant_ranking", "error", length(values),
                "Ranking scores have no variation.")
    }
    if (any(tied_scores)) add_issue("tied_scores", "warning", sum(tied_scores),
                                    "Tied scores have no unique ordering; report how ties are handled.")
    if (length(values) && (all(values >= 0) || all(values <= 0))) {
      add_issue("one_sided_scores", "warning", length(values),
                "Scores have only one sign; confirm the ranking metric and enrichment settings.")
    }
    if (ranked_scope == "unknown") {
      add_issue("ranking_scope_unknown", "info", length(gene),
                "Confirm that the ranking includes all eligible tested genes, not only significant genes.")
    } else if (ranked_scope == "significant_only") {
      add_issue("prefiltered_ranking", "warning", length(gene),
                "Significance filtering changes the ranked population; use the complete eligible ranking for standard GSEA.")
    }
  }
  foreground <- unique(ids[usable])
  background_audit <- NULL
  background <- NULL
  if (method == "ORA") {
    if (is.null(universe)) {
      add_issue("background_not_supplied", "warning", 0L,
                "No experimental background supplied; annotated genes would define the default universe.")
    } else {
      bg <- as.character(universe)
      bg_valid <- !is.na(bg) & nzchar(trimws(bg))
      bg_dup <- bg_valid & (duplicated(bg) | duplicated(bg, fromLast = TRUE))
      bg_padded <- bg_valid & bg != trimws(bg)
      background_audit <- data.frame(background_row_id = seq_along(bg), input_id = bg,
                                      valid_id = bg_valid, duplicated_id = bg_dup,
                                      padded_id = bg_padded,
                                      in_geneset = rep(NA, length(bg)),
                                      stringsAsFactors = FALSE)
      background <- unique(bg[bg_valid])
      if (!length(background)) add_issue("empty_background", "error", 0L,
                                         "The supplied background contains no valid identifiers.")
      if (any(!bg_valid)) add_issue("missing_background_id", "error", sum(!bg_valid),
                                    "Background contains missing or blank identifiers.")
      if (any(bg_dup)) add_issue("duplicate_background_id", "warning", sum(bg_dup),
                                 "Background contains repeated genes; counts use unique genes.")
      if (any(bg_padded)) add_issue("padded_background_id", "warning", sum(bg_padded),
                                    "Background identifiers contain surrounding whitespace.")
      input_audit$in_background[valid_ids] <- ids[valid_ids] %in% background
      outside <- valid_ids & !ids %in% background
      if (any(outside)) add_issue("foreground_outside_background", "error", sum(outside),
                                  "Some foreground genes were not eligible in the supplied background.")
    }
  }
  term_coverage <- NULL
  effective_background <- background
  annotated_genes <- NULL
  n_usable_annotated <- NA_integer_
  if (is.null(geneset)) {
    add_issue("geneset_not_checked", "info", 0L,
              "No gene sets supplied; annotation overlap and term eligibility were not checked.")
  } else {
    gs <- if (is.list(geneset) && !is.data.frame(geneset)) geneset$geneset else geneset
    if (!is.data.frame(gs) || ncol(gs) < 2L) {
      stop("'geneset' must be a term/gene data frame or a collection with $geneset.",
           call. = FALSE)
    }
    if (!all(vapply(gs[1:2], function(x) is.atomic(x) && is.null(dim(x)), logical(1)))) {
      stop("Gene-set term and gene columns must be atomic vectors.", call. = FALSE)
    }
    terms <- as.character(gs[[1]])
    members <- as.character(gs[[2]])
    valid_pair <- !is.na(terms) & nzchar(trimws(terms)) &
      !is.na(members) & nzchar(trimws(members))
    if (any(!valid_pair)) add_issue("invalid_geneset_row", "error", sum(!valid_pair),
                                    "Gene sets contain missing or blank term/gene identifiers.")
    pairs <- unique(data.frame(term_id = terms[valid_pair], gene_id = members[valid_pair],
                                stringsAsFactors = FALSE))
    annotated_genes <- unique(pairs$gene_id)
    input_audit$in_geneset[valid_ids] <- ids[valid_ids] %in% annotated_genes
    n_usable_annotated <- length(intersect(foreground, annotated_genes))
    if (!is.null(background_audit)) {
      rows <- background_audit$valid_id
      background_audit$in_geneset[rows] <- background_audit$input_id[rows] %in% annotated_genes
    }
    if (method == "ORA") {
      effective_background <- if (is.null(background)) {
        annotated_genes
      } else if (ora_background == "annotated") {
        intersect(background, annotated_genes)
      } else {
        background
      }
      eligible_ids <- effective_background
    } else {
      eligible_ids <- foreground
    }
    missing_annotation <- setdiff(foreground, annotated_genes)
    if (length(missing_annotation)) {
      add_issue("unannotated_input", "info", length(missing_annotation),
                "Some usable IDs are absent from these gene sets; this is not evidence of failed ID mapping.")
    }
    no_overlap_severity <- if (ora_background == "supplied") "warning" else "error"
    if (!n_usable_annotated) add_issue("no_geneset_overlap", no_overlap_severity, 0L,
                                      "No usable input IDs overlap the gene sets; check species and ID namespace.")
    term_ids <- unique(pairs$term_id)
    counts <- function(keep) {
      as.integer(table(factor(pairs$term_id[keep], levels = term_ids)))
    }
    raw_size <- counts(rep(TRUE, nrow(pairs)))
    tested_size <- counts(pairs$gene_id %in% eligible_ids)
    input_overlap <- counts(pairs$gene_id %in% intersect(foreground, eligible_ids))
    term_coverage <- data.frame(term_id = term_ids, reference_size = raw_size,
                                tested_size = tested_size, input_overlap = input_overlap,
                                eligible_size = tested_size >= min_gset_size &
                                  tested_size <= max_gset_size,
                                stringsAsFactors = FALSE)
    if (!any(term_coverage$eligible_size)) {
      add_issue("no_eligible_terms", "error", nrow(term_coverage),
                "No terms meet the size bounds after intersection with the tested population.")
    } else if (method == "ORA" &&
               !any(term_coverage$eligible_size & term_coverage$input_overlap > 0L)) {
      add_issue("no_eligible_term_overlap", no_overlap_severity, 0L,
                "Foreground overlaps no size-eligible terms.")
    }
  }
  summary <- data.frame(
    n_input_rows = length(gene), n_valid_id_rows = sum(valid_ids),
    n_usable_rows = sum(usable), n_unique_usable_ids = length(foreground),
    n_duplicate_id_rows = sum(duplicated_ids),
    n_nonfinite_scores = if (method == "GSEA") sum(!finite_scores) else NA_integer_,
    n_tied_score_rows = if (method == "GSEA") sum(tied_scores) else NA_integer_,
    n_background_unique = if (is.null(background)) NA_integer_ else length(background),
    n_effective_background = if (method == "ORA" && !is.null(geneset))
      length(effective_background) else NA_integer_,
    n_usable_annotated = n_usable_annotated,
    n_terms = if (is.null(term_coverage)) NA_integer_ else nrow(term_coverage),
    n_size_eligible_terms = if (is.null(term_coverage)) NA_integer_ else
      sum(term_coverage$eligible_size),
    stringsAsFactors = FALSE
  )
  list(ready = !any(issues$severity == "error"), issues = issues,
       input_audit = input_audit, background_audit = background_audit,
       summary = summary, term_coverage = term_coverage,
       metadata = list(method = method,
                       ranked_scope = if (method == "GSEA") ranked_scope else NA_character_,
                       background_source = if (method == "GSEA") "ranking" else
                         if (is.null(universe)) "annotated_default" else "user_supplied",
                       ora_background = if (method == "ORA") ora_background else NA_character_,
                       min_gset_size = min_gset_size, max_gset_size = max_gset_size,
                       matching = "Exact, case-sensitive identifiers; no mapping or normalization performed.",
                       excluded_from_coverage = "Missing identifiers and nonfinite ranking scores; rows retained in audit.",
                       readiness = "No detected error-level findings; warnings and unassessed design still require review."))
}

#' @rdname checkEnrich
#' @export
checkEnrichInput <- checkEnrich
