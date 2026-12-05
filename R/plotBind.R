#' Plot binding evidence by target gene and biosample
#'
#' @param x A \code{genBind()} summary table.
#' @return A ggplot object showing the fraction of selected experiments with
#'   a reported peak, alongside the observed counts. Rows with unavailable
#'   measurements are labelled separately from observed zeros.
#' @seealso \code{\link{genBind}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#plotbind}{Online function guide}
#' @examples
#' \donttest{
#' plotBind(genBind("Yy1", c("Tcf4", "Tcf7l2", "Id4"), cell = "C2C12", species = "mouse"))
#' }
#' @export
plotBind <- function(x) {
  fields <- c("regulator", "target", "cell", "experiments", "with_peak", "status")
  if (!is.data.frame(x) || !nrow(x) || !all(fields %in% names(x))) {
    stop("Supply a genBind() summary table.", call. = FALSE)
  }
  include_cell <- length(unique(x$cell)) > 1L
  include_regulator <- length(unique(x$regulator)) > 1L
  label <- if (include_regulator) paste(x$regulator, x$target, sep = " \u2192 ") else x$target
  if (include_cell) label <- paste(label, gsub("_", " ", x$cell), sep = " \u00b7 ")
  observed <- which(is.finite(x$experiments) & x$experiments > 0 & is.finite(x$with_peak))
  label[observed] <- paste0(label[observed], "   (", x$with_peak[observed], "/", x$experiments[observed], ")")
  x$label <- factor(label, levels = rev(unique(label)))
  x$fraction <- NA_real_
  x$fraction[observed] <- x$with_peak[observed] / x$experiments[observed]
  x$status_label <- ifelse(x$status == "target_not_listed", "Target unavailable", "No experiments")
  subtitle <- "ChIP-Atlas"
  kb <- attr(x, "provenance")$tss_kb
  if (length(kb) == 1L) subtitle <- paste0(subtitle, " \u00b7 TSS \u00b1", kb, " kb")
  if (!include_cell) subtitle <- paste(subtitle, gsub("_", " ", unique(x$cell)), sep = " \u00b7 ")
  title <- if (include_regulator) "Binding by regulator and target" else paste(unique(x$regulator), "binding")
  plotEvidenceShare(x) + ggplot2::labs(title = title, subtitle = subtitle,
                                     x = "Experiments with a reported peak")
}
