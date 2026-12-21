#' Plot response directions across perturbation contrasts
#'
#' @param x A \code{genReg()} summary table.
#' @param n Maximum number of rows to plot, ranked by number of significant
#'   contrasts. Use \code{Inf} for all supplied rows.
#' @return A ggplot object. Bar segments show the shares of tested contrasts
#'   with significant up, down or unclassified responses. Counts beside each
#'   pair give significant and tested contrasts. Untested pairs carry a label.
#' @seealso \code{\link{genReg}()}, \code{\link{regEvidence}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#plotreg}{Online function guide}
#' @examples
#' \donttest{
#' plotReg(genReg("TP53", direction = "upstream"), n = 8)
#' }
#' @export
plotReg <- function(x, n = 12) {
  fields <- c("gene", "regulator", "response", "significant")
  if (!is.data.frame(x) || !nrow(x) || !all(fields %in% names(x))) {
    stop("Supply a genReg() summary table.", call. = FALSE)
  }
  if (!is.numeric(n) || is.complex(n) || length(n) != 1L || is.na(n) || n < 1 || n != floor(n)) {
    stop("'n' must be a positive whole number or Inf.", call. = FALSE)
  }
  if (anyNA(x$significant) || !all(grepl("^[0-9]+/[0-9]+$", x$significant))) {
    stop("The regulation table contains invalid contrast counts.", call. = FALSE)
  }
  changed <- as.numeric(sub("/.*$", "", x$significant))
  tested <- as.numeric(sub("^.*/", "", x$significant))
  counted <- stringr::str_match(x$response, "^([0-9]+) up / ([0-9]+) down(?: / ([0-9]+) unclassified)?$")
  up <- ifelse(changed == 0, 0, as.numeric(counted[, 2L]))
  down <- ifelse(changed == 0, 0, as.numeric(counted[, 3L]))
  other <- changed - up - down
  if (anyNA(other) || any(changed > tested | other < 0) ||
      any(as.numeric(counted[, 4L]) != other, na.rm = TRUE)) {
    stop("The regulation table contains inconsistent response counts.", call. = FALSE)
  }
  target <- paste(x$regulator, x$gene, sep = " \u2192 ")
  if ("direction" %in% names(x) && anyDuplicated(target)) target <- paste(target, x$direction, sep = " \u00b7 ")
  if ("source" %in% names(x) && anyDuplicated(target)) target <- paste(target, x$source, sep = " \u00b7 ")
  labels <- ifelse(tested == 0, paste0(target, "   (untested)"), paste0(target, "   (", x$significant, ")"))
  index <- utils::head(order(-changed, -tested, target), min(n, nrow(x)))
  denominator <- ifelse(tested[index] > 0, tested[index], 1)
  count <- length(index)
  values <- data.frame(label = factor(rep(labels[index], 3L), levels = rev(unique(labels[index]))),
                       fraction = c(up[index], down[index], other[index]) / rep(denominator, 3L),
                       response = factor(rep(c("Up", "Down", "Unclassified"), each = count),
                                         levels = c("Up", "Down", "Unclassified")))
  shown <- levels(values$response)[levels(values$response) %in% values$response[values$fraction > 0]]
  ggplot2::ggplot(values, ggplot2::aes(.data$fraction, .data$label, fill = .data$response)) +
    ggplot2::geom_col(width = 0.58, position = ggplot2::position_stack(reverse = TRUE)) +
    ggplot2::scale_fill_manual(NULL, values = c(Up = "#AF5032", Down = "#236581", Unclassified = "#ADBAC1"),
                               breaks = shown) +
    ggplot2::scale_x_continuous(labels = function(x) paste0(format(100 * x, trim = TRUE), "%"),
                               expand = ggplot2::expansion(mult = c(0, 0.05)), limits = c(0, 1)) +
    ggplot2::labs(title = "Perturbation response", subtitle = "Significant responses by direction", y = NULL,
                  x = "Share of tested contrasts", caption = "Counts give significant / tested contrasts.") +
    plotEvidenceTheme() + ggplot2::theme(axis.ticks.y = ggplot2::element_blank())
}
