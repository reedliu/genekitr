#' Plot clinical development by drug and indication
#'
#' @param x A \code{genDrug()} data frame.
#' @param n Maximum number of rows, ordered by clinical stage, then report count.
#' @param outcomes Optional \code{genTrial()} result or table of observed trial percentages with columns
#'   \code{nct}, \code{endpoint}, \code{arm}, \code{percent} and \code{n}.
#'   Supply the results of one registered trial shown in the figure. An optional
#'   \code{timepoint} column labels the report period. A trial with unpublished
#'   outcomes retains its registry status in the chart.
#' @return A ggplot or an editable patchwork figure. Reported registry stages,
#'   study status and mechanism curation are shown when available. Outcomes
#'   are plotted by trial arm with their denominators.
#' @seealso \code{\link{genDrug}()}, \code{\link{genTrial}()}\cr
#'   \href{https://reedliu.github.io/genekitr/variants.html#plotdrug}{Online function guide}
#' @export
plotDrug <- function(x, n = 12L, outcomes = NULL) {
  columns <- c("gene", "drug", "disease", "action", "indication_stage", "reports")
  if (!is.data.frame(x) || !all(columns %in% names(x)) || !is.numeric(x$reports)) {
    stop("Supply a genDrug() table.", call. = FALSE)
  }
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1 || n != floor(n)) {
    stop("'n' must be a positive whole number or Inf.", call. = FALSE)
  }
  reports <- attr(x, "clinical_reports")
  stages <- c(PRECLINICAL = "Preclinical", IND = "IND", EARLY_PHASE_1 = "Early Phase 1",
              PHASE_1 = "Phase 1", PHASE_1_2 = "Phase 1/2", PHASE_2 = "Phase 2",
              PHASE_2_3 = "Phase 2/3", PHASE_3 = "Phase 3", PREAPPROVAL = "Pre-approval",
              APPROVAL = "Approval", PHASE_4 = "Phase 4")
  x <- x[x$indication_stage %in% names(stages) & is.finite(x$reports) & x$reports > 0, , drop = FALSE]
  if (!nrow(x)) stop("No reported clinical stages to plot.", call. = FALSE)
  x$stage <- factor(x$indication_stage, levels = names(stages))
  x <- utils::head(x[order(-as.integer(x$stage), -x$reports, x$drug), , drop = FALSE], n)
  integrated <- drugEvidencePanels(x, reports, outcomes, stages)
  if (!is.null(integrated)) return(integrated)
  label <- tools::toTitleCase(tolower(x$drug))
  if (length(unique(x$gene)) > 1L) label <- paste(label, x$gene, sep = " \u00b7 ")
  if (length(unique(x$disease)) > 1L) label <- paste0(label, "\n", x$disease)
  action <- ifelse(is.na(x$action), "Action unavailable", tolower(gsub("_", " ", x$action)))
  label <- paste(label, action, sep = " \u00b7 ")
  keys <- as.character(seq_len(nrow(x)))
  x$plot_row <- factor(keys, levels = rev(keys))
  labels <- stats::setNames(stringr::str_wrap(label, width = 42), keys)
  title <- if (length(unique(x$disease)) == 1L) unique(x$disease) else "Drug indications"
  subtitle <- if (length(unique(x$gene)) == 1L) unique(x$gene)
  ggplot2::ggplot(x, ggplot2::aes(x = .data$stage, y = .data$plot_row)) +
    ggplot2::geom_point(ggplot2::aes(size = .data$reports), colour = "#176681") +
    ggplot2::scale_x_discrete(labels = stages, expand = ggplot2::expansion(add = 0.6)) +
    ggplot2::scale_y_discrete(labels = labels) +
    ggplot2::scale_size_area(name = "Clinical reports", max_size = 5,
                            breaks = evidenceCountBreaks(x$reports)) +
    ggplot2::labs(title = tools::toTitleCase(title), subtitle = subtitle,
                  x = "Reported development stage", y = NULL) +
    plotEvidenceTheme() +
    ggplot2::theme(axis.ticks.y = ggplot2::element_blank(),
                   panel.grid.major.y = ggplot2::element_line(colour = "#E1E8EB", linewidth = 0.35))
}
