#' Prepare selected genes and backgrounds for ORA
#'
#' Build each group's selected list and eligible background from a differential
#' expression table.
#' @param de Data frame with one row per gene and group. Supply the complete
#'   result tables, including genes above the adjusted P value cutoff.
#' @param gene_col,group_col,effect_col,p_adjust_col Column names for the
#'   mapped gene ID, group, signed effect and adjusted P value.
#' @param eligible_col Optional logical column marking genes eligible for
#'   selection. Missing eligibility is recorded as unknown.
#' @param p_cutoff Maximum adjusted P value for foreground selection.
#' @param effect_cutoff Minimum absolute effect for foreground selection.
#' @param direction Select positive effects (\code{"up"}), negative effects
#'   (\code{"down"}), or both directions. Zero effects stay in the
#'   universe when their statistics are available.
#'
#' @return A list. \code{gene_lists} and \code{universe} are ready for
#'   \code{compareORA()}. \code{audit} records whether each input gene was selected or
#'   eligible. \code{summary} gives counts by group.
#' @details Genes with finite effects and adjusted P values are eligible
#'   unless excluded by \code{eligible_col}. Missing or blank IDs are
#'   flagged and excluded. A gene with an unavailable statistic cannot
#'   enter the foreground or its selection universe. Duplicate mapped IDs
#'   within a group produce an error. A filtered input table cannot recover
#'   the eligible background. Use one group label per cell type and contrast.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#prepareora}{Online function guide}
#' @export
#' @examples
#' de <- data.frame(gene_id = c("A", "B", "A", "C"),
#'                  group = c("NK", "NK", "T", "T"),
#'                  log2fc = c(1.2, -0.1, -1.5, 0.3),
#'                  p_adjust = c(0.01, 0.7, 0.02, 0.6))
#' x <- prepareORA(de, direction = "up")
#' x$summary
#' x$audit
prepareORA <- function(de, gene_col = "gene_id", group_col = "group",
                       effect_col = "log2fc", p_adjust_col = "p_adjust",
                       eligible_col = NULL, p_cutoff = 0.05, effect_cutoff = 0,
                       direction = c("both", "up", "down")) {
  direction <- match.arg(direction)
  de_input <- readEnrichmentColumns(de, list(gene_col, group_col, effect_col, p_adjust_col),
                                    eligible_col)
  gene <- de_input$gene
  group <- de_input$group
  eligible <- de_input$eligible
  finite_number <- function(x) is.numeric(x) && !is.complex(x) &&
    length(x) == 1L && is.finite(x)
  if (!finite_number(p_cutoff) || p_cutoff < 0 || p_cutoff > 1 ||
      !finite_number(effect_cutoff) || effect_cutoff < 0) {
    stop("Use a P value cutoff between zero and one and a nonnegative effect cutoff.",
         call. = FALSE)
  }
  statistic_column <- function(x) is.numeric(x) && !is.complex(x) && is.null(dim(x))
  effect <- de[[effect_col]]
  adjusted <- de[[p_adjust_col]]
  if (!statistic_column(effect) || !statistic_column(adjusted)) {
    stop("Supply numeric effect and adjusted P value columns.", call. = FALSE)
  }
  if (any(is.finite(adjusted) & (adjusted < 0 | adjusted > 1))) {
    stop("Adjusted P values must be between zero and one.", call. = FALSE)
  }
  gene_valid <- !is.na(gene) & nzchar(trimws(gene))
  checkEnrichmentDuplicates(gene[gene_valid], group[gene_valid])

  stats_available <- is.finite(effect) & is.finite(adjusted)
  in_universe <- gene_valid & stats_available & !is.na(eligible) & eligible
  direction_matches <- switch(direction, both = effect != 0, up = effect > 0,
                              down = effect < 0)
  passes_p_cutoff <- is.finite(adjusted) & adjusted <= p_cutoff
  passes_effect_cutoff <- is.finite(effect) & abs(effect) >= effect_cutoff
  selected <- in_universe & passes_p_cutoff & passes_effect_cutoff & direction_matches
  status <- rep("background_only", nrow(de))
  status[selected] <- "selected"
  status[!stats_available] <- "unavailable_statistics"
  status[eligible %in% FALSE] <- "ineligible"
  status[is.na(eligible)] <- "unknown_eligibility"
  status[!gene_valid] <- "missing_gene"
  audit <- data.frame(input_row_id = seq_len(nrow(de)), group = group, gene_id = gene,
                      effect = effect, p_adjust = adjusted, eligible = eligible,
                      statistics_available = stats_available,
                      passes_p_cutoff = passes_p_cutoff,
                      passes_effect_cutoff = passes_effect_cutoff,
                      matches_direction = direction_matches,
                      in_universe = in_universe, selected = selected, status = status)
  rows <- split(seq_len(nrow(de)), factor(group, levels = unique(group)))
  foregrounds <- lapply(rows, function(i) gene[i[selected[i]]])
  universes <- lapply(rows, function(i) gene[i[in_universe[i]]])
  list(gene_lists = foregrounds, universe = universes, audit = audit,
       summary = data.frame(group = names(rows), input_rows = as.integer(lengths(rows)),
                            universe_size = as.integer(lengths(universes)),
                            foreground_size = as.integer(lengths(foregrounds))),
       settings = list(gene_col = gene_col, group_col = group_col, effect_col = effect_col,
                       p_adjust_col = p_adjust_col, eligible_col = eligible_col,
                       p_cutoff = p_cutoff, effect_cutoff = effect_cutoff,
                       direction = direction))
}

readEnrichmentColumns <- function(de, columns, eligible_col) {
  if (!is.null(eligible_col)) columns <- c(columns, list(eligible_col))
  column_name <- function(x) is.character(x) && length(x) == 1L &&
    !is.na(x) && nzchar(x)
  if (!is.data.frame(de) || !nrow(de) || anyDuplicated(names(de)) ||
      !all(vapply(columns, column_name, logical(1L))) ||
      anyDuplicated(unlist(columns))) {
    stop("Supply a nonempty DE table and distinct column names.", call. = FALSE)
  }
  absent <- setdiff(unlist(columns), names(de))
  if (length(absent)) {
    stop("Missing DE columns: ", paste(sQuote(absent), collapse = ", "), ".", call. = FALSE)
  }
  id_column <- function(x) (is.character(x) || is.factor(x) ||
    (is.numeric(x) && !is.complex(x))) && is.null(dim(x))
  ids <- lapply(columns[1:2], function(name) de[[name]])
  if (!all(vapply(ids, id_column, logical(1L)))) {
    stop("Supply gene and group ID vectors.", call. = FALSE)
  }
  group <- as.character(ids[[2L]])
  if (anyNA(group) || any(!nzchar(trimws(group)))) {
    stop("Every DE row needs a nonempty group label.", call. = FALSE)
  }
  eligible <- if (is.null(eligible_col)) rep(TRUE, nrow(de)) else de[[eligible_col]]
  if (!is.logical(eligible) || !is.null(dim(eligible))) {
    stop("'eligible_col' must name a logical vector.", call. = FALSE)
  }
  list(gene = as.character(ids[[1L]]), group = group, eligible = eligible)
}

checkEnrichmentDuplicates <- function(gene, group) {
  index <- anyDuplicated(data.frame(group, gene))
  if (index) {
    stop(sprintf("Duplicate mapped gene '%s' in group '%s'. Resolve duplicates before enrichment.",
                 gene[index], group[index]), call. = FALSE)
  }
}
