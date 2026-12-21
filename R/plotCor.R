#' Plot paired measurements and their correlation
#'
#' @param x A result from \code{genCor()}.
#' @param log In scatter plots, display \code{log2(value + 1)} on both axes. The default uses
#'   it for nonnegative TCGA Spearman results. Correlation statistics
#'   refer to the measurements supplied to \code{genCor()}.
#' @return An editable ggplot object. Grouped or adjusted results use a
#'   forest plot with sample counts and 95 percent bootstrap intervals.
#'   Other results use a scatter plot with one point per complete pair.
#' @seealso \code{\link{genCor}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#plotcor}{Online function guide}
#' @export
plotCor <- function(x, log = NULL) {
  if (!inherits(x, "genCor")) stop("Supply a result from genCor().", call. = FALSE)
  if (!is.null(x$measure)) return(plotCorForest(x))
  s <- x$summary
  source <- x$provenance
  label <- if (s$method == "spearman") "Spearman rho" else "Pearson r"
  p_label <- if (s$p == 0) "P < 2.2e-308" else paste("P =", sprintf("%.2g", s$p))
  labels <- c(s$x, s$y)
  title <- paste(s$x, "and", s$y)
  tcga <- identical(source$source, "cBioPortal TCGA PanCancer Atlas")
  valid_log <- all(x$data$x >= 0 & x$data$y >= 0)
  if (is.null(log)) log <- tcga && s$method == "spearman" && valid_log
  if (!is.logical(log) || length(log) != 1L || is.na(log) || (log && !valid_log)) {
    stop("Use a logical 'log' setting and nonnegative measurements for log axes.", call. = FALSE)
  }
  if (tcga) {
    methylation <- startsWith(labels, "methylation_")
    if (any(methylation)) {
      labels[methylation] <- paste(labels[methylation], "(HM450 beta value)")
      expression <- startsWith(labels, "expression_")
      labels[expression] <- paste(labels[expression], "(batch-normalized RSEM)")
    } else {
      labels <- paste(labels, "(batch-normalized RSEM)")
    }
  } else if (all(c("rna_unit", "protein_unit") %in% names(source))) {
    units <- c(rna = source$rna_unit, protein = source$protein_unit)
    assays <- c(rna = "RNA", protein = "Protein")
    known <- labels %in% names(units)
    labels[known] <- paste0(assays[labels[known]], " (", units[labels[known]], ")")
    if (all(known) && length(x$gene) == 1L && !is.na(x$gene)) {
      title <- paste(x$gene, "RNA and protein")
    }
  }
  pairs <- x$data
  if (log) {
    pairs[c("x", "y")] <- lapply(pairs[c("x", "y")], function(z) log1p(z) / log(2))
    labels <- paste0("log2(", labels, " + 1)")
  }
  scale_note <- if (log && s$method == "pearson") " (original scale)" else ""
  stat <- sprintf("%s = %.2f%s  |  n = %d  |  %s", label, s$estimate, scale_note, s$pairs, p_label)
  ggplot2::ggplot(pairs, ggplot2::aes(.data$x, .data$y)) +
    ggplot2::geom_point(colour = "#236079", alpha = 0.48, size = 1.45) +
    ggplot2::labs(title = title, subtitle = stat,
                  x = labels[1L], y = labels[2L],
                  caption = source$label %||% paste(c(source$source, source$study), collapse = " | ")) +
    plotEvidenceTheme()
}

plotCorForest <- function(x) {
  data <- x$summary
  data$model <- factor(data$model, levels = c("Unadjusted", "Adjusted"))
  groups <- unique(data[c("group", "pairs")])
  groups <- groups[rev(seq_len(nrow(groups))), ]
  positions <- seq_len(nrow(groups))
  data$position <- match(data$group, groups$group)
  adjusted <- length(x$adjust) > 0L
  if (adjusted) {
    data$position <- data$position + ifelse(data$model == "Adjusted", 0.17, -0.17)
  }
  labels <- sprintf("%s\nn = %d", stringr::str_wrap(groups$group, width = 17), groups$pairs)
  incomplete <- unique(data$group[data$status != "ok"])
  labels[groups$group %in% incomplete] <- paste0(labels[groups$group %in% incomplete], " *")
  source <- x$provenance
  caption <- source$label %||% paste(c(source$source, source$study), collapse = " | ")
  caption <- stringr::str_wrap(caption, width = 43)
  if (length(incomplete)) caption <- paste(caption, "* See estimate status in the result table.", sep = "\n")
  visible <- is.finite(data$estimate)
  intervals <- with(data, is.finite(lower) & is.finite(upper))
  subtitle <- if (adjusted) stringr::str_wrap(paste("Adjusted for", toString(x$adjust)), width = 38)
  axis <- if (x$method == "spearman") "Spearman rho" else "Pearson r"
  title <- stringr::str_wrap(paste(x$measure, collapse = " and "), width = 32)
  ggplot2::ggplot(data, ggplot2::aes(x = .data$estimate, y = .data$position,
                                     colour = .data$model, shape = .data$model)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.45, colour = "#9BA7AE") +
    ggplot2::geom_errorbar(data = data[intervals, , drop = FALSE],
      ggplot2::aes(xmin = .data$lower, xmax = .data$upper), orientation = "y", width = 0) +
    ggplot2::geom_point(data = data[visible, , drop = FALSE], size = 2.7) +
    ggplot2::scale_y_continuous(breaks = positions, labels = labels,
      limits = range(positions) + c(-0.45, 0.45)) +
    ggplot2::scale_colour_manual(values = c(Unadjusted = "#4E6878", Adjusted = "#A64B2A")) +
    ggplot2::scale_shape_manual(values = c(Unadjusted = 16, Adjusted = 18)) +
    ggplot2::labs(title = title, subtitle = subtitle,
                  x = paste0(axis, "\n95% bootstrap CI"), y = NULL, caption = caption,
                  colour = NULL, shape = NULL) +
    plotEvidenceTheme() +
    ggplot2::theme(axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                   plot.title.position = "plot", plot.caption.position = "plot",
                   plot.title = ggplot2::element_text(size = 10, lineheight = 1.1),
                   axis.text.y = ggplot2::element_text(lineheight = 0.95),
                   legend.position = if (adjusted) "top" else "none",
                   legend.text = ggplot2::element_text(margin = ggplot2::margin(l = 5, r = 5)))
}
