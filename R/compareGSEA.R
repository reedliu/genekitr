#' Compare GSEA results across groups
#'
#' Run GSEA on each group's ranked genes and find pathways driven by shared or different
#' genes.
#' @param rankings Named list of decreasing named numeric ranking vectors,
#'   or the output of \code{prepareGSEA()}.
#' @param geneset Term-to-gene table, or a collection with that table in
#'   \code{$geneset}. Identifiers match the ranking namespace.
#' @param min_gset_size,max_gset_size Inclusive gene-set size limits after
#'   intersecting each set with each ranking.
#' @param ranked_scope Scope declaration for manually supplied rankings.
#'   Prepared rankings carry their own declaration.
#' @param adjust_scope Benjamini--Hochberg correction within each group
#'   (\code{"per_group"}) or across all tested group-term pairs
#'   (\code{"all_groups"}).
#' @param fdr_cutoff Threshold for the \code{significant} column.
#' @param reference Optional group name for descriptive comparisons.
#' @param seed Nonnegative integer seed used independently for each group.
#' @param n_perm_simple Positive integer number of preliminary permutations.
#'   Increase it if fgsea reports unestimated P values due to score imbalance.
#' @param workers Maximum number of groups to compute concurrently on macOS
#'   or Linux. Windows uses one worker.
#'
#' @return A list. \code{results} gives one row per group and term, including test
#'   status, normalized enrichment score (\code{NES}) and adjusted P value where
#'   available. \code{leading_edge} lists the genes driving each result. With
#'   \code{reference}, \code{comparison} summarizes overlap and \code{edge_comparison}
#'   identifies shared, added and lost genes.
#' @details Each group is ranked separately. Terms that fail coverage,
#'   cover the entire ranking, or have no engine P value retain their status.
#'   Cross-group comparisons describe NES direction and leading-edge overlap.
#'   Group-level inference requires a separate test. The caller's RNG state
#'   is restored when the analysis ends.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#comparegsea}{Online function guide}
#' @export
#' @examples
#' \dontrun{
#' rankings <- list(NK = c(A = 4, B = 3, C = 1, D = -1, E = -3, F = -4),
#'                  T = c(A = -4, B = -3, C = -1, D = 1, E = 3, F = 4))
#' gs <- data.frame(term = rep(c("T1", "T2"), each = 2), gene = c("A", "B", "E", "F"))
#' fit <- compareGSEA(rankings, gs, min_gset_size = 2, reference = "NK")
#' fit$results
#' }
compareGSEA <- function(rankings, geneset, min_gset_size = 10, max_gset_size = 500,
                        ranked_scope = c("unknown", "all_tested", "significant_only"),
                        adjust_scope = c("per_group", "all_groups"),
                        fdr_cutoff = 0.05, reference = NULL, seed = 1L,
                        n_perm_simple = 1000L, workers = 1L) {
  ranked_scope <- match.arg(ranked_scope)
  adjust_scope <- match.arg(adjust_scope)
  original_rankings <- rankings
  if (inherits(rankings, "genekitr_gsea_inputs")) {
    ranked_scope <- rankings$ranked_scope
    rankings <- rankings$rankings
  }
  groups <- names(rankings)
  if (!is.list(rankings) || is.data.frame(rankings) || !length(rankings) ||
      is.null(groups) || anyNA(groups) || any(!nzchar(trimws(groups))) ||
      anyDuplicated(groups)) {
    stop("'rankings' must be a nonempty list with distinct group names.", call. = FALSE)
  }
  if (is.null(geneset)) stop("Supply a term and gene table.", call. = FALSE)
  if (!is.null(reference) &&
      (!is.character(reference) || length(reference) != 1L || !reference %in% groups)) {
    stop("'reference' must name a ranking group.", call. = FALSE)
  }
  if (!is.numeric(fdr_cutoff) || is.complex(fdr_cutoff) || length(fdr_cutoff) != 1L ||
      !is.finite(fdr_cutoff) || fdr_cutoff < 0 || fdr_cutoff > 1) {
    stop("'fdr_cutoff' must be between zero and one.", call. = FALSE)
  }
  if (!is.numeric(seed) || is.complex(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed < 0 || seed > .Machine$integer.max || seed != floor(seed)) {
    stop("'seed' must be a nonnegative integer.", call. = FALSE)
  }
  if (!is.numeric(n_perm_simple) || is.complex(n_perm_simple) || length(n_perm_simple) != 1L ||
      !is.finite(n_perm_simple) || n_perm_simple < 1 || n_perm_simple > .Machine$integer.max ||
      n_perm_simple != floor(n_perm_simple)) {
    stop("'n_perm_simple' must be a positive integer.", call. = FALSE)
  }
  if (!is.numeric(workers) || is.complex(workers) || length(workers) != 1L ||
      !is.finite(workers) || workers < 1 || workers > .Machine$integer.max ||
      workers != floor(workers)) {
    stop("'workers' must be a positive integer.", call. = FALSE)
  }
  if (!requireNamespace("fgsea", quietly = TRUE) ||
      !requireNamespace("BiocParallel", quietly = TRUE)) {
    stop("Install fgsea and BiocParallel with BiocManager to run grouped GSEA.", call. = FALSE)
  }
  rng <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  rng_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(rng_kind))
    if (!is.null(rng)) assign(".Random.seed", rng, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  })
  qc <- lapply(rankings, checkEnrich, method = "GSEA", geneset = geneset,
               ranked_scope = ranked_scope, min_gset_size = min_gset_size,
               max_gset_size = max_gset_size)
  if ("invalid_geneset_row" %in% qc[[1L]]$issues$code) {
    stop("Gene sets contain missing or blank term/gene identifiers.", call. = FALSE)
  }
  gs <- if (is.data.frame(geneset)) geneset else geneset$geneset
  terms <- qc[[1L]]$term_coverage$term_id
  pathways <- lapply(split(as.character(gs[[2L]]), factor(gs[[1L]], levels = terms)), unique)
  invalid_rank <- c("empty_input", "missing_id", "duplicate_id", "nonfinite_score",
                    "unsorted_ranking", "constant_ranking")

  run_group <- function(group) {
    engine_warnings <- character()
    ranks <- rankings[[group]]
    coverage <- qc[[group]]$term_coverage
    status <- rep("outside_size", length(terms))
    full <- coverage$tested_size == length(ranks) & coverage$eligible_size
    status[full] <- "covers_ranking"
    eligible <- coverage$eligible_size & !full
    valid <- !any(qc[[group]]$issues$code %in% invalid_rank)
    status[eligible] <- if (valid) "no_engine_result" else "invalid_ranking"
    if (!valid) status[] <- "invalid_ranking"
    row <- data.frame(group = rep(group, length(terms)), term_id = terms,
                      ranking_size = rep(length(ranks), length(terms)),
                      term_size = coverage$tested_size, status,
                      ES = rep(NA_real_, length(terms)), NES = rep(NA_real_, length(terms)),
                      p_value = rep(NA_real_, length(terms)),
                      log2_error = rep(NA_real_, length(terms)), stringsAsFactors = FALSE)
    edge <- stats::setNames(rep(list(character()), length(terms)), terms)
    if (valid && any(eligible)) {
      set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
               sample.kind = "Rejection")
      fit <- withCallingHandlers(
        fgsea::fgseaMultilevel(pathways = pathways[eligible], stats = ranks,
                              minSize = min_gset_size, maxSize = max_gset_size,
                              nPermSimple = n_perm_simple, BPPARAM = BiocParallel::SerialParam()),
        warning = function(w) {
          engine_warnings <<- c(engine_warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      )
      found <- match(fit$pathway, terms)
      row$ES[found] <- fit$ES
      row$NES[found] <- fit$NES
      row$p_value[found] <- fit$pval
      row$log2_error[found] <- fit$log2err
      row$status[found] <- ifelse(is.finite(fit$pval) & is.finite(fit$NES),
                                 "tested", "engine_unavailable")
      edge[found] <- fit$leadingEdge
    }
    list(results = row, edges = edge, warnings = engine_warnings)
  }
  effective_workers <- if (.Platform$OS.type == "windows") 1L else min(workers, length(groups))
  fits <- if (effective_workers > 1L) {
    parallel::mclapply(groups, run_group, mc.cores = effective_workers, mc.set.seed = FALSE,
                       mc.preschedule = FALSE)
  } else {
    lapply(groups, run_group)
  }
  failed <- vapply(fits, function(fit) inherits(fit, "try-error") || is.null(fit), logical(1L))
  if (any(failed)) {
    stop("GSEA worker failed for: ", paste(groups[failed], collapse = ", "),
         ". Run with workers = 1 to inspect the error.", call. = FALSE)
  }
  names(fits) <- groups
  edges <- lapply(fits, "[[", "edges")
  warnings <- lapply(fits, "[[", "warnings")
  result <- do.call(rbind, lapply(unname(fits), "[[", "results"))
  rownames(result) <- NULL
  result$p_adjust <- rep(NA_real_, nrow(result))
  tested <- which(result$status == "tested")
  families <- if (adjust_scope == "per_group") split(tested, result$group[tested]) else list(tested)
  for (i in families) result$p_adjust[i] <- stats::p.adjust(result$p_value[i], method = "BH")
  result$significant <- result$p_adjust <= fdr_cutoff
  leading_edge <- do.call(rbind, lapply(groups, function(group) {
    genes <- edges[[group]]
    n <- lengths(genes)
    id <- as.character(unlist(genes, use.names = FALSE))
    data.frame(group = rep(group, length(id)), term_id = rep(terms, n),
               gene_id = id, rank = match(id, names(rankings[[group]])),
               score = unname(rankings[[group]][id]), stringsAsFactors = FALSE)
  }))
  paired <- if (is.null(reference)) NULL else compareGSEAEdges(result, edges, reference)
  summary <- do.call(rbind, lapply(groups, function(group) {
    rows <- result[result$group == group, , drop = FALSE]
    data.frame(group = group, ranked_genes = length(rankings[[group]]),
               tested = sum(rows$status == "tested"),
               significant = sum(rows$significant, na.rm = TRUE),
               outside_size = sum(rows$status == "outside_size"),
               covers_ranking = sum(rows$status == "covers_ranking"),
               invalid_ranking = sum(rows$status == "invalid_ranking"),
               p_value_unavailable = sum(rows$status %in% c("no_engine_result", "engine_unavailable")))
  }))
  structure(list(results = result, diagnostics = qc, engine_warnings = warnings,
       summary = summary,
       leading_edge = leading_edge, comparison = paired$comparison,
       edge_comparison = paired$genes,
       metadata = list(r_version = as.character(getRversion()),
                       fgsea_version = as.character(utils::packageVersion("fgsea")),
                       seed = seed, n_perm_simple = n_perm_simple, workers = effective_workers,
                       ranked_scope = ranked_scope, adjust_scope = adjust_scope),
       inputs = list(rankings = original_rankings, geneset = geneset,
                     min_gset_size = min_gset_size, max_gset_size = max_gset_size,
                     ranked_scope = ranked_scope, adjust_scope = adjust_scope,
                     fdr_cutoff = fdr_cutoff, reference = reference, seed = seed,
                     n_perm_simple = n_perm_simple, workers = workers)),
            class = "genekitr_gsea_result")
}

compareGSEAEdges <- function(result, edges, reference) {
  baseline <- result[result$group == reference, , drop = FALSE]
  groups <- setdiff(names(edges), reference)
  compared <- lapply(groups, function(group) {
    selected <- result[result$group == group, , drop = FALSE]
    common <- baseline$status == "tested" & selected$status == "tested"
    a <- edges[[reference]][common]
    b <- edges[[group]][common]
    shared <- Map(intersect, a, b)
    added <- Map(setdiff, b, a)
    lost <- Map(setdiff, a, b)
    counts <- function(x) {
      out <- rep(NA_integer_, nrow(baseline))
      out[common] <- lengths(x)
      out
    }
    same_direction <- rep(NA, nrow(baseline))
    same_direction[common] <- sign(baseline$NES[common]) == sign(selected$NES[common])
    direction <- rep("unavailable", nrow(baseline))
    direction[common] <- ifelse(same_direction[common], "same", "opposite")
    zero <- common & (baseline$NES %in% 0 | selected$NES %in% 0)
    direction[zero] <- "zero_NES"
    labels <- c("shared", "group_only", "reference_only")
    sets <- list(shared, added, lost)
    genes <- do.call(rbind, Map(function(label, entries) {
      sizes <- lengths(entries)
      data.frame(group = rep(group, sum(sizes)), reference = rep(reference, sum(sizes)),
                 term_id = rep(names(entries), sizes), status = rep(label, sum(sizes)),
                 gene_id = as.character(unlist(entries, use.names = FALSE)))
    }, labels, sets))
    n_shared <- counts(shared)
    n_added <- counts(added)
    n_lost <- counts(lost)
    total <- n_shared + n_added + n_lost
    list(comparison = data.frame(group = selected$group, reference = baseline$group,
                                 term_id = baseline$term_id, comparable = common,
                                 reference_status = baseline$status, group_status = selected$status,
                                 direction = direction,
                                 reference_term_size = baseline$term_size,
                                 group_term_size = selected$term_size,
                                 reference_nes = baseline$NES, group_nes = selected$NES,
                                 same_direction = same_direction,
                                 reference_p_adjust = baseline$p_adjust,
                                 group_p_adjust = selected$p_adjust,
                                 reference_significant = baseline$significant,
                                 group_significant = selected$significant,
                                 shared_genes = n_shared, group_only_genes = n_added,
                                 reference_only_genes = n_lost,
                                 jaccard = n_shared / ifelse(total > 0L, total, NA_real_)),
         genes = genes)
  })
  list(comparison = do.call(rbind, lapply(compared, "[[", "comparison")),
       genes = do.call(rbind, lapply(compared, "[[", "genes")))
}

#' @export
print.genekitr_gsea_result <- function(x, ..., row.names = FALSE) {
  cat("Grouped GSEA (BH scope: ", x$metadata$adjust_scope, ")\n", sep = "")
  print(x$summary, row.names = row.names, ...)
  if (x$metadata$ranked_scope != "all_tested") {
    cat("Ranking scope: ", x$metadata$ranked_scope,
        ". Review ranking completeness in $diagnostics.\n", sep = "")
  }
  if (any(lengths(x$engine_warnings) > 0L)) {
    cat("See $engine_warnings for fgsea messages by group.\n")
  }
  cat("Use gseaPathway() for a pathway's results and leading-edge genes.\n")
  invisible(x)
}

#' Inspect one pathway across GSEA groups
#'
#' Extract a single pathway from \code{compareGSEA()} to see which genes drive it in
#' each group.
#' @param fit Result from \code{compareGSEA()}.
#' @param term_id Exact term ID used in the gene-set table.
#' @param gene_id Optional gene IDs to trace with \code{pathwayGenes()}.
#' @param group Optional group name for the gene lookup.
#'
#' @return A list. \code{results} holds the pathway statistics and \code{leading_edge}
#'   gives the contributing genes by group. If a reference was used, \code{comparison}
#'   and \code{edge_comparison} describe overlap with that group. When
#'   \code{gene_id} is supplied, \code{genes} gives the gene lookup.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#gseapathway}{Online function guide}
#' @export
#' @examples
#' \dontrun{
#' # fit is returned by compareGSEA().
#' gseaPathway(fit, "T1")$leading_edge
#' }
gseaPathway <- function(fit, term_id, gene_id = NULL, group = NULL) {
  if (!is.list(fit) || !is.data.frame(fit$results) ||
      !all(c("group", "term_id", "status") %in% names(fit$results)) ||
      !is.data.frame(fit$leading_edge) || !"term_id" %in% names(fit$leading_edge)) {
    stop("Supply a result from compareGSEA().", call. = FALSE)
  }
  if (!is.character(term_id) || length(term_id) != 1L ||
      !term_id %in% fit$results$term_id) {
    stop("Use a term ID from fit$results$term_id.", call. = FALSE)
  }
  select_term <- function(table) {
    if (is.null(table)) return(NULL)
    table[table$term_id == term_id, , drop = FALSE]
  }
  result <- list(results = select_term(fit$results), leading_edge = select_term(fit$leading_edge),
                 comparison = select_term(fit$comparison), edge_comparison = select_term(fit$edge_comparison))
  if (!is.null(gene_id) || !is.null(group)) result$genes <- pathwayGenes(fit, term_id, gene_id, group)
  result
}
