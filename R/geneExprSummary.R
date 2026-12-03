exprTop <- function(data, org = "human") {
  if (is.null(data$tissue)) data$tissue <- rep(NA_character_, nrow(data))
  if (is.null(data$detected_fraction)) data$detected_fraction <- rep(NA_real_, nrow(data))
  columns <- c("input_row", "input_id", "gene", "atlas", "group", "unit", "expression",
               "tissue", "detected_fraction")
  empty <- data[FALSE, columns, drop = FALSE]
  empty$rank <- empty$groups_measured <- empty$groups_at_half_peak <- integer()
  include <- data$atlas %in% c("gtex", "immune", "cell", "dice", "fetal")
  if (org == "mouse" && "sample_type" %in% names(data)) {
    include <- include | (data$atlas == "tumor" & data$sample_type %in% "Untreated baseline")
  }
  data <- data[include & is.finite(data$expression), columns]
  by_tissue <- ifelse(is.na(data$tissue), "", data$tissue)
  groups <- split(seq_len(nrow(data)), list(data$atlas, data$input_row, by_tissue), drop = TRUE)
  result <- lapply(groups, function(rows) {
    profile <- data[rows, , drop = FALSE]
    measured <- length(unique(profile$group))
    peak <- max(profile$expression)
    if (peak <= 0) {
      # Keep a row for a measured profile with no positive expression.
      top <- profile[1L, , drop = FALSE]
      top$group <- NA_character_
      top$detected_fraction <- NA_real_
      top$rank <- NA_integer_
      top$groups_at_half_peak <- 0L
    } else {
      ranks <- as.integer(rank(-profile$expression, ties.method = "min"))
      show <- which(ranks <= 3L & profile$expression > 0)
      show <- show[order(ranks[show], profile$group[show])]
      top <- profile[show, , drop = FALSE]
      top$rank <- ranks[show]
      top$groups_at_half_peak <- length(unique(profile$group[profile$expression >= peak / 2]))
    }
    top$groups_measured <- measured
    top
  })
  top <- dplyr::bind_rows(c(list(empty), result))
  top[order(top$input_row, match(top$atlas, data$atlas)), , drop = FALSE]
}

exprSimpleContrast <- function(contrast, gtex = "gtex_median" %in% names(contrast)) {
  columns <- c(gene = "gene", cancer = "cancer", tumor = "tumor_median",
               tcga_normal = "normal_median")
  if (gtex) columns <- c(columns, gtex_normal = "gtex_median")
  if (length(unique(contrast$atlas)) > 1L) {
    columns <- c(columns, atlas = "atlas", unit = "unit")
  }
  out <- contrast[unname(columns)]
  names(out) <- names(columns)
  out$consistent <- rep(NA, nrow(out))
  if (gtex) {
    tcga_direction <- sign(out$tumor - out$tcga_normal)
    gtex_direction <- sign(out$tumor - out$gtex_normal)
    compared <- tcga_direction %in% c(-1, 1) & gtex_direction %in% c(-1, 1)
    out$consistent[compared] <- tcga_direction[compared] == gtex_direction[compared]
  }
  out
}

#' @export
print.genekitr_expr <- function(x, ...) {
  organism <- if (identical(x$sources$organism[1L], "mouse")) "Mouse" else "Human"
  cat(organism, " gene expression | ", toString(x$sources$release), "\n", sep = "")
  if (nrow(x$top)) {
    cat("\nHighest expression within each source\n")
    if (any(x$top$atlas == "fetal")) cat("Fetal cell types are ranked within each organ.\n")
    if (any(x$top$atlas == "tumor")) cat("Mouse tumor models are ranked at untreated baseline.\n")
    top <- x$top[c("gene", "atlas", "group", "expression", "unit")]
    top$group[is.na(top$group)] <- "(no positive values)"
    fetal <- which(!is.na(x$top$tissue))
    top$group[fetal] <- paste(x$top$tissue[fetal], top$group[fetal], sep = " / ")
    top$at_half_peak <- paste(x$top$groups_at_half_peak, x$top$groups_measured, sep = "/")
    if (length(fetal)) top$detected_pct <- 100 * x$top$detected_fraction
    print(utils::head(top, 12L), row.names = FALSE, digits = 4)
    if (nrow(top) > 12L) cat("See $top for all high-expression groups.\n")
  }
  if (nrow(x$activation)) {
    cat("\nDICE resting and activated T cells (reported group means in TPM)\n")
    print(utils::head(x$activation[c("gene", "cell_type", "resting", "activated", "fold_change")], 12L),
          row.names = FALSE, digits = 4)
    if (nrow(x$activation) > 12L) cat("See $activation for all comparisons.\n")
  }
  contrasts <- x$contrast
  toil_rows <- contrasts$atlas %in% "toil"
  toil <- if (length(toil_rows)) contrasts[toil_rows, , drop = FALSE] else contrasts[FALSE, , drop = FALSE]
  if (length(toil_rows)) contrasts <- contrasts[!toil_rows, , drop = FALSE]
  if (nrow(contrasts)) {
    cat("\nTCGA primary tumor vs. solid tissue normal\n")
    print(utils::head(exprSimpleContrast(contrasts, gtex = FALSE), 12L), row.names = FALSE, digits = 4)
    cat("Median expression on the Xena log2(norm_value + 1) scale.\n")
  }
  if (nrow(toil)) {
    cat("\nToil tumor expression under three normal references\n")
    print(utils::head(exprSimpleContrast(toil), 12L), row.names = FALSE, digits = 4)
    cat("Median expression on the ", exprToilUnit, " scale.\n", sep = "")
    cat("Consistent means the tumor median is higher than both normal medians or lower than both.\n")
    cat("NA indicates a missing comparison or a tumor median equal to a normal median.\n")
  }
  if (nrow(x$contrast)) {
    cat("See $contrast for paired comparisons, donor counts and control status.\n")
  }
  if (nrow(contrasts) > 12L || nrow(toil) > 12L) {
    cat("Console preview. Open $simple to see all ", nrow(x$contrast), " comparison rows.\n", sep = "")
  }
  unresolved <- x$status[x$status$status != "available", , drop = FALSE]
  if (nrow(unresolved)) {
    cat("\nUnresolved input and source combinations\n")
    print(utils::head(unique(unresolved[c("input_id", "atlas", "status", "message")]), 5L),
          row.names = FALSE)
    cat("See $status for lookup details.\n")
  }
  cat("\n", nrow(x$data), " expression rows in $data. Source metadata in $sources.\n", sep = "")
  invisible(x)
}
