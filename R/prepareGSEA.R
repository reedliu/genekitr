#' Prepare gene rankings for GSEA
#'
#' Use signed statistics from all tested genes to build one ranking per group.
#' @param de Data frame containing the differential expression results.
#' @param score_col Name of the numeric ranking statistic column, such as a
#'   signed Wald statistic. Defaults to \code{"stat"}, the column used by
#'   \code{cellDE()}. Its sign determines the enrichment direction.
#' @param gene_col,group_col Names of the mapped gene and group columns.
#' @param eligible_col Optional logical column defining eligible rows.
#' @param ranked_scope Whether the input is complete, significance-filtered,
#'   or of unknown scope.
#'
#' @return A list. \code{rankings} holds named numeric vectors for \code{compareGSEA()}.
#'   \code{audit} records each input row's rank or reason for exclusion, and
#'   \code{summary} gives counts by group.
#' @details Missing genes, nonfinite scores and ineligible rows are recorded
#'   in the audit. Duplicate gene IDs in the retained ranking require explicit
#'   resolution. Ties preserve input row order. The ranking uses the supplied
#'   statistic without applying a significance threshold.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#preparegsea}{Online function guide}
#' @export
#' @examples
#' de <- data.frame(gene_id = c("A", "B", "C"), group = "NK", stat = c(-1, 2, 0))
#' prepareGSEA(de, ranked_scope = "all_tested")$rankings
prepareGSEA <- function(de, score_col = "stat", gene_col = "gene_id", group_col = "group",
                        eligible_col = NULL,
                        ranked_scope = c("unknown", "all_tested", "significant_only")) {
  ranked_scope <- match.arg(ranked_scope)
  if (missing(score_col) && is.data.frame(de) && !"stat" %in% names(de)) {
    stop("Set 'score_col' to the name of your signed ranking statistic column.", call. = FALSE)
  }
  if (missing(group_col) && is.data.frame(de) && nrow(de) && !"group" %in% names(de)) {
    stop("No 'group' column found. Set 'group_col' or add one group label for a single contrast.",
         call. = FALSE)
  }
  columns <- list(gene_col, group_col, score_col)
  de_input <- readEnrichmentColumns(de, columns, eligible_col)
  gene <- de_input$gene
  group <- de_input$group
  eligible <- de_input$eligible
  score <- de[[score_col]]
  if (!is.numeric(score) || is.complex(score) || !is.null(dim(score))) {
    stop("'score_col' must name a numeric ranking statistic.", call. = FALSE)
  }
  valid_gene <- !is.na(gene) & nzchar(trimws(gene))
  retained <- valid_gene & is.finite(score) & eligible %in% TRUE
  checkEnrichmentDuplicates(gene[retained], group[retained])
  status <- rep("ranked", nrow(de))
  status[!is.finite(score)] <- "unavailable_score"
  status[eligible %in% FALSE] <- "ineligible"
  status[is.na(eligible)] <- "unknown_eligibility"
  status[!valid_gene] <- "missing_gene"
  rows <- split(seq_len(nrow(de)), factor(group, levels = unique(group)))
  ranks <- rep(NA_integer_, nrow(de))
  tied <- rep(FALSE, nrow(de))
  rankings <- lapply(rows, function(i) {
    i <- i[retained[i]]
    ordered <- i[order(-score[i], i)]
    ranks[ordered] <<- seq_along(ordered)
    values <- score[ordered]
    tied[ordered] <<- duplicated(values) | duplicated(values, fromLast = TRUE)
    stats::setNames(values, gene[ordered])
  })
  audit <- data.frame(input_row_id = seq_len(nrow(de)), group, gene_id = gene,
                      score, status, rank = ranks, tied_score = tied)
  summary <- data.frame(group = names(rows), input_rows = as.integer(lengths(rows)),
                        ranked_genes = as.integer(lengths(rankings)),
                        excluded_rows = as.integer(lengths(rows) - lengths(rankings)),
                        tied_score_rows = vapply(rows, function(i) sum(tied[i]), integer(1L)),
                        row.names = NULL)
  structure(list(rankings = rankings, audit = audit, summary = summary,
                 ranked_scope = ranked_scope), class = "genekitr_gsea_inputs")
}

#' @export
print.genekitr_gsea_inputs <- function(x, ..., row.names = FALSE) {
  cat("GSEA rankings (scope: ", x$ranked_scope, ")\n", sep = "")
  print(x$summary, row.names = row.names, ...)
  cat("See $audit for original rows, rank positions and exclusion reasons.\n")
  invisible(x)
}
