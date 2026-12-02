#' Plot pathway evidence across groups
#'
#' @param x Result from `cellEnrichment()`, `compareORA()`, `compareGSEA()`,
#'   or `importEnrich()`.
#' @param terms Term IDs to display. By default, show the first `n_term` terms
#'   ordered by their smallest available adjusted P value across groups.
#' @param n_term Maximum number of terms to show when `terms` is omitted.
#' @param fdr_cutoff Adjusted P value threshold for marking a term within a group.
#' @param wrap_length Width for wrapping term names.
#' @param ... Arguments passed to `plot_theme()`.
#' @return A ggplot object. Its data include the displayed term IDs, effect
#'   metric, significance and test status for source-data export.
#' @details Grouped GSEA uses the signed normalized enrichment score (NES).
#'   Grouped ORA uses observed over expected overlap and retains tested zero
#'   overlaps. Imported ORA uses fold enrichment when available and otherwise
#'   shows the available rich factor or gene count. Circles mark within-group
#'   significance. Gray cells with a cross flag unavailable results, including
#'   terms absent from a filtered export. The plot describes results from each
#'   group. Formal group differences require a direct contrast.
#' @export
#' @examples
#' gs <- data.frame(term = c("T1", "T2"), gene = c("A", "B"))
#' fit <- compareORA(list(NK = "A", T = "B"), c("A", "B"), gs, min_gset_size = 1)
#' plotPathway(fit)
plotPathway <- function(x, terms = NULL, n_term = 10, fdr_cutoff = 0.05,
                        wrap_length = 34, ...) {
  if (!is.numeric(fdr_cutoff) || is.complex(fdr_cutoff) || length(fdr_cutoff) != 1L || !is.finite(fdr_cutoff) ||
      fdr_cutoff < 0 || fdr_cutoff > 1) {
    stop("'fdr_cutoff' must be between zero and one.", call. = FALSE)
  }
  if (!is.numeric(n_term) || is.complex(n_term) || length(n_term) != 1L || !is.finite(n_term) ||
      n_term < 1 || n_term != trunc(n_term)) {
    stop("'n_term' must be a positive integer.", call. = FALSE)
  }
  if (!is.numeric(wrap_length) || is.complex(wrap_length) || length(wrap_length) != 1L ||
      !is.finite(wrap_length) || wrap_length < 1) {
    stop("'wrap_length' must be positive.", call. = FALSE)
  }

  significance_label <- "Adjusted P"
  if (is.data.frame(x)) {
    info <- attr(x, "enrichment_source", exact = TRUE)
    if (is.null(info)) stop("Pass the table through importEnrich() first.", call. = FALSE)
    statistic <- intersect(c("p.adjust", "qvalue"), names(x))
    scores <- intersect(c("FoldEnrich", "RichFactor", "Count"), names(x))
    scores <- scores[vapply(x[scores], function(value) {
      is.numeric(value) && any(is.finite(value))
    }, logical(1L))]
    if (info$method == "GSEA") scores <- "NES"
    if (!length(scores)) stop("The imported result has no supported pathway metric.", call. = FALSE)
    score <- scores[1L]
    score_label <- c(NES = "Normalized enrichment score", FoldEnrich = "Fold enrichment",
                     RichFactor = "Rich factor", Count = "Gene count")[[score]]
    group <- if ("Cluster" %in% names(x)) x$Cluster else if ("query" %in% names(x)) x$query
    if (is.null(group)) group <- rep(info$tool, nrow(x))
    if (identical(utils::head(statistic, 1L), "qvalue")) {
      significance_label <- if (info$tool %in% c("gsea", "panther", "shinygo")) "FDR" else "q-value"
    }
    adjusted <- if (length(statistic)) x[[statistic[1L]]] else rep(NA_real_, nrow(x))
    data <- data.frame(group = group, term_id = x$ID, term_name = x$Description,
                       score = x[[score]], adjusted = adjusted,
                       status = rep("reported", nrow(x)))
  } else {
    method <- enrichmentRunMethod(x)
    data <- x$results
    data$adjusted <- data$p_adjust
    data$term_name <- data$term_id
    collection <- x$inputs$geneset
    if (is.list(collection) && !is.data.frame(collection) &&
        is.data.frame(collection$geneset_name) && ncol(collection$geneset_name) >= 2L) {
      names_table <- collection$geneset_name
      description <- names_table[[2L]][match(data$term_id, names_table[[1L]])]
      valid <- !is.na(description) & nzchar(description)
      data$term_name[valid] <- as.character(description[valid])
    }
    score <- if (method == "GSEA") "NES" else "FoldEnrich"
    score_label <- if (method == "GSEA") "Normalized enrichment score" else "Fold enrichment"
    data$score <- if (method == "GSEA") data$NES else
      with(data, overlap * background_size / (term_size * foreground_size))
  }
  if (!nrow(data)) stop("There are no pathway rows to plot.", call. = FALSE)
  if (anyNA(data$group) || any(!nzchar(trimws(data$group)))) {
    stop("Every pathway row needs a group label.", call. = FALSE)
  }
  if (anyDuplicated(data[c("group", "term_id")])) {
    stop("Supply one row per group and term ID. Plot separate analyses independently.",
         call. = FALSE)
  }
  available <- data$status %in% c("tested", "reported") & is.finite(data$score)
  data$score[!available] <- NA_real_
  data$adjusted[!available] <- NA_real_
  ordered <- unique(data$term_id[order(data$adjusted, data$term_id, na.last = TRUE)])
  selected <- if (is.null(terms)) utils::head(ordered, n_term) else unique(as.character(terms))
  if (!length(selected) || !all(selected %in% ordered)) {
    stop("'terms' must contain term IDs present in the result.", call. = FALSE)
  }
  labels <- as.character(data$term_name[match(selected, data$term_id)])
  missing <- is.na(labels) | !nzchar(labels)
  labels[missing] <- selected[missing]
  repeated <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
  labels[repeated] <- paste0(labels[repeated], " (", selected[repeated], ")")

  groups <- unique(as.character(data$group))
  grid <- expand.grid(group = groups, term_id = selected, stringsAsFactors = FALSE)
  grid <- merge(grid, data, by = c("group", "term_id"), all.x = TRUE, sort = FALSE)
  grid$status[is.na(grid$status)] <- "not_reported"
  grid$group <- factor(grid$group, levels = groups)
  grid$term_id <- factor(grid$term_id, levels = rev(selected))
  grid$significant <- ifelse(is.finite(grid$adjusted), grid$adjusted <= fdr_cutoff, NA)
  marked <- grid[grid$significant %in% TRUE, , drop = FALSE]
  untested <- grid[!is.finite(grid$score), , drop = FALSE]
  status_labels <- c(significant = paste0(significance_label, " \u2264 ", fdr_cutoff),
                     unavailable = "Unavailable")

  p <- ggplot2::ggplot(grid, ggplot2::aes(x = .data$group, y = .data$term_id)) +
    ggplot2::geom_tile(ggplot2::aes(fill = .data$score), colour = "white", linewidth = 0.7) +
    ggplot2::geom_point(data = marked, ggplot2::aes(shape = "significant"),
                        colour = "#202020", fill = "white", size = 1.8, stroke = 0.45) +
    ggplot2::geom_point(data = untested, ggplot2::aes(shape = "unavailable"),
                        colour = "#464646", size = 2, stroke = 0.5) +
    ggplot2::scale_shape_manual(name = NULL, values = c(significant = 21, unavailable = 4),
                                labels = status_labels, guide = ggplot2::guide_legend(order = 2)) +
    ggplot2::scale_y_discrete(labels = stats::setNames(stringr::str_wrap(labels, wrap_length),
                                                        selected)) +
    ggplot2::scale_x_discrete(labels = function(x) stringr::str_wrap(x, 10),
                              guide = ggplot2::guide_axis(n.dodge = if (length(groups) > 6) 2 else 1)) +
    ggplot2::labs(x = NULL, y = NULL) +
    plot_theme(...) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   panel.border = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(size = ggplot2::rel(0.88)),
                   axis.ticks = ggplot2::element_blank(),
                   legend.position = "right")
  guide <- ggplot2::guide_colourbar(order = 1, display = "rectangles")
  if (score == "NES") {
    limit <- max(abs(grid$score), .Machine$double.eps, na.rm = TRUE)
    p + ggplot2::scale_fill_gradient2(name = score_label, low = "#A64C00", mid = "#FAFAFA",
                                      high = "#165B87", limits = c(-limit, limit),
                                      na.value = "#D9D9D9", guide = guide)
  } else if (score == "FoldEnrich") {
    p + ggplot2::scale_fill_gradient2(name = score_label, midpoint = 1,
                                      low = "#A64C00", mid = "#FAFAFA", high = "#165B87",
                                      na.value = "#D9D9D9", guide = guide)
  } else {
    p + ggplot2::scale_fill_gradient(name = score_label, low = "#F5FAFC", high = "#156682",
                                     na.value = "#D9D9D9", guide = guide)
  }
}
