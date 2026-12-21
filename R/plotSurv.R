#' Plot Kaplan–Meier curves with an at-risk table
#'
#' @param x A result from \code{genSurv()}.
#' @return An editable patchwork plot with Kaplan–Meier curves and a risk table.
#' @details Bands are pointwise 95 percent log-log confidence intervals.
#'   Crosses mark censoring. The risk table counts patients still at risk
#'   immediately before each displayed time. P is from the log-rank test.
#' @seealso \code{\link{genSurv}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#plotsurv}{Online function guide}
#' @export
plotSurv <- function(x) {
  if (!inherits(x, "genSurv")) stop("Supply a result from genSurv().", call. = FALSE)
  fit <- x$fit
  levels <- x$summary$group
  curves <- data.frame(time = fit$time, estimate = fit$surv, lower = fit$lower,
                       upper = fit$upper, censor = fit$n.censor, group = rep(levels, fit$strata))
  baseline <- data.frame(time = 0, estimate = 1, lower = 1, upper = 1, censor = 0, group = levels)
  curves <- rbind(baseline, curves)
  curves <- curves[order(curves$group, curves$time), , drop = FALSE]
  curves$group <- factor(curves$group, levels = levels)
  bands <- dplyr::bind_rows(lapply(split(curves, curves$group), function(group) {
    n <- nrow(group)
    intervals <- group[rep(seq_len(n - 1L), each = 2L), ]
    intervals$time <- as.vector(rbind(group$time[-n], group$time[-1L]))
    intervals
  }))
  end <- max(curves$time)
  ticks <- pretty(c(0, end), n = 5L)
  ticks <- ticks[ticks >= 0 & ticks <= end]
  risk <- expand.grid(time = ticks, group = levels, stringsAsFactors = FALSE)
  risk$n <- mapply(function(time, group) sum(x$data$time >= time & x$data$group == group),
                   risk$time, risk$group)
  risk$group <- factor(risk$group, levels = rev(levels))
  colours <- c(Low = "#236079", High = "#A64B2A")
  source <- x$provenance
  statistic <- if (is.finite(x$logrank_p)) paste("Log-rank P =", format.pval(x$logrank_p, digits = 2L))
  notes <- paste(c(statistic, "Shading shows 95% pointwise CI. Crosses mark censoring."),
                 collapse = "\n")
  axis <- ggplot2::scale_x_continuous(breaks = ticks, limits = c(0, end),
                                       expand = ggplot2::expansion(mult = c(0.045, 0.035)))
  p <- ggplot2::ggplot(curves, ggplot2::aes(.data$time, .data$estimate, colour = .data$group)) +
    ggplot2::geom_ribbon(data = bands,
      ggplot2::aes(x = .data$time, ymin = .data$lower, ymax = .data$upper, fill = .data$group),
      inherit.aes = FALSE, alpha = 0.14, na.rm = TRUE) +
    ggplot2::geom_step(ggplot2::aes(linetype = .data$group), linewidth = 0.75) +
    ggplot2::geom_point(data = curves[curves$censor > 0, ], shape = 3, size = 1.6, stroke = 0.45,
                        show.legend = FALSE) +
    axis + ggplot2::scale_y_continuous(breaks = seq(0, 1, 0.25), limits = c(0, 1)) +
    ggplot2::scale_colour_manual(values = colours) +
    ggplot2::scale_fill_manual(values = colours, guide = "none") +
    ggplot2::scale_linetype_manual(values = c(Low = "solid", High = "longdash")) +
    ggplot2::labs(title = paste(x$measurement, "and survival"),
       subtitle = source$label %||% paste(c(source$source, source$study), collapse = " | "),
       x = NULL,
       y = paste(x$endpoint %||% "Survival", "probability"),
       colour = NULL, linetype = NULL, caption = notes) +
    plotEvidenceTheme() +
    ggplot2::theme(plot.caption.position = "panel",
                   axis.text.x = ggplot2::element_blank(),
                   plot.caption = ggplot2::element_text(hjust = 0, margin = ggplot2::margin(t = 3)))
  table <- ggplot2::ggplot(risk, ggplot2::aes(.data$time, .data$group, label = .data$n)) +
    ggplot2::geom_text(size = 3.1, colour = "#26343F") + axis +
    ggplot2::labs(title = "Number at risk", x = paste0("Follow-up (", x$unit, ")"), y = NULL) +
    plotEvidenceTheme() +
    ggplot2::theme(axis.ticks = ggplot2::element_blank(),
      axis.line = ggplot2::element_blank(), plot.title.position = "panel",
      plot.title = ggplot2::element_text(size = 9, margin = ggplot2::margin(b = 3)),
      plot.margin = ggplot2::margin(6, 12, 8, 10))
  patchwork::wrap_plots(p, table, ncol = 1, heights = c(3.6, 1.35))
}
