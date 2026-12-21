#' Plot pathway response after perturbing a regulator
#'
#' @param x Result from \code{pathwayReg()}.
#' @param n Maximum number of study rows, ordered by count of reported genes.
#'   Use \code{Inf} for all rows.
#' @return A ggplot. The stacked counts show genes with the same, opposite,
#'   mixed or unavailable direction in the reported perturbation records.
#' @seealso \code{pathwayReg()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/enrichment.html#pathwayreg}{Online function guide}
#' @export
plotPathwayReg <- function(x, n = 10L) {
  rows <- x$summary
  if (!is.data.frame(rows) || !nrow(rows)) {
    stop("Supply a pathwayReg() result with reported perturbation responses.", call. = FALSE)
  }
  if (!is.numeric(n) || is.complex(n) || length(n) != 1L || is.na(n) || n < 1 || n != floor(n)) {
    stop("'n' must be a positive whole number or Inf.", call. = FALSE)
  }
  rows <- utils::head(rows, min(n, nrow(rows)))
  label <- paste(rows$source, rows$study, sep = " / ")
  if (anyDuplicated(label) || length(unique(rows$cell)) > 1L) {
    label <- paste(label, ifelse(is.na(rows$cell), "Cell unspecified", rows$cell), sep = " / ")
  }
  method <- ifelse(is.na(rows$method), "", paste0(" / ", rows$method))
  label <- paste0(label, method)
  rows$label <- factor(label, levels = rev(unique(label)))
  values <- tidyr::pivot_longer(rows, c("same", "opposite", "mixed", "unavailable"),
                                 names_to = "direction", values_to = "count")
  directions <- c(same = "Same", opposite = "Opposite", mixed = "Mixed", unavailable = "Unavailable")
  values$direction <- factor(unname(directions[values$direction]), levels = unname(directions))
  query <- x$provenance$query
  context <- if (is.null(query$cell)) "" else paste0(" (", query$cell, ")")
  ggplot2::ggplot(values, ggplot2::aes(.data$count, .data$label, fill = .data$direction)) +
    ggplot2::geom_col(width = 0.64, position = ggplot2::position_stack(reverse = TRUE)) +
    ggplot2::scale_fill_manual(NULL, values = c(Same = "#216582", Opposite = "#AF5032",
                                               Mixed = "#796295", Unavailable = "#ADBAC1")) +
    ggplot2::labs(title = paste(query$regulator, "perturbation in", query$term),
                  subtitle = paste0(rows$input_genes[1L], " pathway genes with signed input statistics", context),
                  x = "Pathway genes with a reported response", y = NULL) +
    plotEvidenceTheme()
}
