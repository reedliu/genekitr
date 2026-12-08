#' Plot mutation frequencies or matched tumor RNA
#'
#' @param x A summary or sample table returned by \code{genMut()}, or the
#'   result of \code{genMutEffect()}.
#' @param expr Optional RNA gene to plot when the table includes multiple RNA genes.
#' @return A ggplot object for display, styling or export with \code{ggsave()}.
#' @details Summary plots show the fraction of profiled samples with a reported
#'   mutation, with counts beside the gene names. Expression plots show individual
#'   profiled samples with available RNA, grouped by mutation status and sample
#'   type. The y-axis uses log2(batch-normalized RSEM + 1). Black lines mark
#'   group medians. Points are samples, and some patients contribute more than one.
#'   For `genMutEffect()` results, points are patients within each sample type.
#' @seealso \code{\link{genMut}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#plotmut}{Online function guide}
#' @examples
#' \donttest{
#' plotMut(genMut(c("JAK1", "JAK2", "B2M")))
#' plotMut(genMut("JAK1", expr = "CD274"))
#' }
#' @export
plotMut <- function(x, expr = NULL) {
  if (inherits(x, "genMutEffect")) return(plotMutEffect(x))
  if (!is.data.frame(x) || !nrow(x) || !"gene" %in% names(x)) {
    stop("Supply a summary or sample table from genMut().", call. = FALSE)
  }
  study <- attr(x, "provenance")$study
  cohort <- if (length(study) == 1L) toupper(sub("_tcga_pan_can_atlas_2018$", "", study))
  source <- if (length(cohort)) paste("TCGA", cohort, "\u00b7 cBioPortal") else "TCGA PanCancer Atlas"
  if (all(c("mutated_samples", "profiled_samples", "fraction") %in% names(x))) {
    x <- x[order(x$fraction, x$gene, na.last = FALSE), , drop = FALSE]
    label <- sprintf("%s   (%s/%s)", x$gene, x$mutated_samples, x$profiled_samples)
    x$label <- factor(label, levels = unique(label))
    x$status_label <- "No profiled samples"
    return(plotEvidenceShare(x) + ggplot2::labs(title = "Somatic mutation frequency", subtitle = source,
      x = "Profiled samples with a reported mutation"))
  }
  if (!all(c("sample", "sample_type", "status") %in% names(x)) || length(unique(x$gene)) != 1L) {
    stop("Use genMut(..., expr = ...) for one mutation gene to plot RNA.", call. = FALSE)
  }
  if (anyNA(x$sample) || anyDuplicated(x$sample)) {
    stop("Supply one row per sample for the mutation-expression plot.", call. = FALSE)
  }
  expr <- mutRnaGene(x, expr)
  values <- x[[paste0("expression_", expr)]]
  keep <- x$status %in% c("no_mutation_reported", "mutation_reported") & is.finite(values)
  if (!any(keep) || any(values[keep] < 0)) {
    stop("No valid RNA expression is available for the profiled samples.", call. = FALSE)
  }
  x <- x[keep, , drop = FALSE]
  x$value <- log2(values[keep] + 1)
  x$group <- factor(x$status, levels = c("no_mutation_reported", "mutation_reported"),
                    labels = c("No mutation\nreported", "Mutation\nreported"))
  x$sample_type[is.na(x$sample_type)] <- "Sample type unavailable"
  x <- x[order(x$sample_type, x$group, x$sample), , drop = FALSE]
  counts <- as.data.frame(table(x$sample_type, x$group), responseName = "n")
  names(counts)[1:2] <- c("sample_type", "group")
  counts$label <- paste0("n = ", counts$n)
  ggplot2::ggplot(x, ggplot2::aes(.data$group, .data$value, colour = .data$group, shape = .data$group)) +
    ggplot2::geom_point(alpha = 0.48, size = 1.15,
      position = ggplot2::position_jitter(width = 0.18, height = 0, seed = 19)) +
    ggplot2::stat_summary(fun = stats::median, geom = "crossbar", width = 0.38,
                           linewidth = 0.38, colour = "#172633") +
    ggplot2::geom_text(data = counts, ggplot2::aes(x = .data$group, y = Inf, label = .data$label),
                       inherit.aes = FALSE, colour = "#486071", size = 2.9, vjust = 1.65) +
    ggplot2::scale_x_discrete(drop = FALSE) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.14))) +
    ggplot2::scale_colour_manual(values = c("#516C7C", "#A9482A"), guide = "none") +
    ggplot2::scale_shape_manual(values = c(16, 17), guide = "none") +
    ggplot2::facet_wrap(ggplot2::vars(.data$sample_type)) +
    ggplot2::labs(title = paste(expr, "expression by", unique(x$gene), "mutation status"),
                  subtitle = source, x = NULL, y = "log2(batch-normalized RSEM + 1)") +
    plotEvidenceTheme()
}

mutRnaGene <- function(x, expr) {
  columns <- sub("^expression_", "", grep("^expression_", names(x), value = TRUE))
  if (is.null(expr) && length(columns) == 1L) expr <- columns
  if (!is.character(expr) || length(expr) != 1L || is.na(expr) || !toupper(expr) %in% toupper(columns)) {
    stop("Choose an RNA gene from the expression columns with 'expr'.",
         choiceExamples(columns), " Use expr in genMut() to request more RNA genes.", call. = FALSE)
  }
  columns[match(toupper(expr), toupper(columns))]
}

plotMutEffect <- function(x) {
  observations <- attr(x, "data")
  grouping <- attr(x, "grouping")
  labels <- mutEffectLabels(grouping)
  if (startsWith(grouping, "cna_")) labels <- labels[as.character(-2:2)]
  observations$group <- factor(observations$group, levels = names(labels))
  counts <- as.data.frame(x)
  counts$group <- factor(counts$group, levels = names(labels))
  counts$label <- paste0("n = ", counts$n)
  medians <- counts[counts$n >= 2L, , drop = FALSE]
  study <- attr(x, "provenance")$study
  source <- if (length(study) && isExprPortalStudy(study)) {
    paste("TCGA", toupper(sub("_tcga_pan_can_atlas_2018$", "", study)), "\u00B7 cBioPortal")
  } else study
  title <- if (startsWith(grouping, "cna_")) {
    paste(attr(x, "expr"), "RNA by", sub("^cna_", "", grouping), "copy number")
  } else {
    paste(attr(x, "expr"), "RNA by", attr(x, "variant_gene"), "variant group")
  }
  ggplot2::ggplot(observations, ggplot2::aes(.data$group, .data$value)) +
    ggplot2::geom_point(colour = "#236079", alpha = 0.56, size = 1.3,
      position = ggplot2::position_jitter(width = 0.19, height = 0, seed = 19)) +
    ggplot2::geom_crossbar(data = medians, ggplot2::aes(y = .data$median,
      ymin = .data$median, ymax = .data$median), width = 0.37, linewidth = 0.36,
      colour = "#172633") +
    ggplot2::geom_text(data = counts, ggplot2::aes(y = Inf, label = .data$label),
      colour = "#486071", size = 2.9, vjust = 1.65) +
    ggplot2::facet_wrap(ggplot2::vars(.data$sample_type)) +
    ggplot2::scale_x_discrete(labels = labels) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.18))) +
    ggplot2::labs(title = title, subtitle = source, x = NULL, y = "log2(batch-normalized RSEM + 1)") +
    plotEvidenceTheme()
}
