#' Plot pathway enrichment across groups
#'
#' @param fit A result from \code{compareGSEA()}.
#' @param terms Pathway IDs to display, in row order. By default the NES view
#'   displays up to ten terms ordered by their smallest adjusted P value.
#'   Supply one term for the leading-edge view.
#' @param groups Group names to display, in column order. Defaults to all groups.
#' @param type Use \code{"nes"} for stored normalized enrichment scores or
#'   \code{"leading_edge"} for gene membership in a selected term.
#' @param genes Optional gene IDs for the leading-edge view. By default it
#'   displays up to 15 genes found in at least one selected group's leading
#'   edge, including both shared and group-specific patterns when available.
#' @return An editable ggplot. Tile data retain the source values and status.
#'   The NES view marks significance as recorded by \code{compareGSEA()}.
#'   The leading-edge view distinguishes genes outside a group's ranking and
#'   terms without a test result.
#' @seealso \code{compareGSEA()}, \code{pathwayGenes()}
#' @export
plotGSEACompare <- function(fit, terms = NULL, groups = NULL,
                            type = c("nes", "leading_edge"), genes = NULL) {
  type <- match.arg(type)
  if (!inherits(fit, "genekitr_gsea_result") || !nrow(fit$results)) {
    stop("Supply a result from compareGSEA().", call. = FALSE)
  }
  data <- fit$results
  groups <- gseaComparisonSelection(groups, unique(data$group), "groups")
  data <- data[data$group %in% groups, , drop = FALSE]
  if (is.null(terms) && type == "nes") {
    terms <- utils::head(unique(data$term_id[order(data$p_adjust, na.last = TRUE)]), 10L)
  }
  terms <- gseaComparisonSelection(terms, unique(data$term_id), "terms")
  if (type == "leading_edge") {
    if (length(terms) != 1L) stop("Choose one term for the leading-edge plot.", call. = FALSE)
    return(plotGSEACompareEdge(fit, terms, groups, genes))
  }
  if (!is.null(genes)) stop("Use 'genes' with type = 'leading_edge'.", call. = FALSE)

  data <- data[data$term_id %in% terms, , drop = FALSE]
  data$group <- factor(data$group, levels = groups)
  data$term_id <- factor(data$term_id, levels = rev(terms))
  data$fill_nes <- ifelse(data$status == "tested" & is.finite(data$NES), data$NES, NA_real_)
  significant <- which(!is.na(data$fill_nes) & data$significant)
  limit <- max(c(0, abs(data$fill_nes)), na.rm = TRUE)
  if (limit == 0) limit <- 1
  collection <- fit$inputs$geneset
  descriptions <- if (is.list(collection) && !is.data.frame(collection)) collection$geneset_name
  labels <- enrichmentDescriptions(terms, descriptions)
  hallmark <- labels == terms & startsWith(terms, "HALLMARK_")
  labels[hallmark] <- gsub("_", " ", sub("^HALLMARK_", "", labels[hallmark]))
  repeats <- duplicated(labels) | duplicated(labels, fromLast = TRUE)
  labels[repeats] <- paste0(labels[repeats], " (", terms[repeats], ")")
  notes <- "Grey = test unavailable"
  if (length(significant)) notes <- paste("Dot = significant", notes, sep = "  |  ")
  scope <- fit$metadata$adjust_scope
  cutoff <- fit$inputs$fdr_cutoff
  if (length(scope) && length(cutoff)) {
    adjustment <- if (scope == "per_group") "within each group" else "across groups"
    notes <- paste0(notes, "\nBH adjusted P <= ", format(cutoff), " ", adjustment)
  }
  ggplot2::ggplot(data, ggplot2::aes(.data$group, .data$term_id, fill = .data$fill_nes)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
    ggplot2::geom_point(data = data[significant, , drop = FALSE], shape = 21,
                        size = 2.1, colour = "#172633", fill = "white") +
    ggplot2::scale_fill_gradient2(low = "#286B98", mid = "#FAF8F2", high = "#AD4F2A",
      limits = c(-limit, limit), na.value = "#D9DFE2", name = "NES") +
    ggplot2::scale_y_discrete(labels = stats::setNames(stringr::str_wrap(labels, 33), terms)) +
    ggplot2::labs(x = NULL, y = NULL, caption = notes) +
    plotGSEACompareTheme()
}

gseaComparisonSelection <- function(value, choices, field) {
  if (is.null(value)) return(choices)
  if (!is.character(value) || !length(value) || anyDuplicated(value) ||
      !all(value %in% choices)) {
    stop("Choose distinct '", field, "' from the fitted result.", call. = FALSE)
  }
  value
}

plotGSEACompareEdge <- function(fit, term, groups, genes) {
  if (is.null(genes)) {
    edge <- fit$leading_edge
    edge <- unique(edge[edge$term_id == term & edge$group %in% groups, c("group", "gene_id", "rank")])
    if (!nrow(edge)) stop("This term has no saved leading-edge genes in the selected groups.", call. = FALSE)
    ranked <- split(edge$rank, edge$gene_id)
    best_rank <- vapply(ranked, min, numeric(1L))
    ranked_ids <- names(ranked)[order(best_rank, names(ranked))]
    # Shared membership is assessed over groups with a result for this term.
    term_results <- fit$results[fit$results$term_id == term, , drop = FALSE]
    tested <- sum(term_results$group %in% groups & term_results$status == "tested")
    shared <- names(ranked)[lengths(ranked) == tested]
    genes <- utils::head(unique(c(utils::head(intersect(ranked_ids, shared), 7L),
                               utils::head(setdiff(ranked_ids, shared), 8L), ranked_ids)), 15L)
  }
  if (!is.character(genes) || !length(genes) || anyNA(genes) ||
      any(!nzchar(trimws(genes))) || anyDuplicated(trimws(genes))) {
    stop("Supply distinct gene IDs for the selected pathway.", call. = FALSE)
  }
  genes <- trimws(genes)
  data <- pathwayGenes(fit, term, genes, group = groups)
  if (!all(data$in_pathway)) stop("Choose genes that are members of the selected pathway.", call. = FALSE)
  data <- unique(data[c("group", "gene_id", "term_id", "in_analysis", "contributes",
                        "term_status", "rank", "score")])
  data$group <- factor(data$group, levels = groups)
  data$gene_id <- factor(data$gene_id, levels = rev(genes))
  data$membership <- ifelse(data$term_status != "tested", "Test unavailable",
    ifelse(!data$in_analysis, "Outside ranking",
      ifelse(data$contributes %in% TRUE, "Leading edge", "Ranked, outside edge")))
  palette <- c("Leading edge" = "#286B98", "Ranked, outside edge" = "#DBEAF0",
               "Outside ranking" = "#FAF8F2", "Test unavailable" = "#D9DFE2")
  data$membership <- factor(data$membership, levels = names(palette))
  ggplot2::ggplot(data, ggplot2::aes(.data$group, .data$gene_id, fill = .data$membership)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
    ggplot2::geom_point(ggplot2::aes(shape = .data$membership), size = 1.8,
                        colour = "#172633", fill = "white", na.rm = TRUE) +
    ggplot2::scale_fill_manual(values = palette, name = NULL) +
    ggplot2::scale_shape_manual(values = stats::setNames(c(21, NA, 4, 95), names(palette)), guide = "none") +
    ggplot2::guides(fill = ggplot2::guide_legend(ncol = 2)) +
    ggplot2::labs(title = term, x = NULL, y = NULL,
                  caption = "Circle = leading edge  |  Cross = outside ranking  |  Dash = test unavailable") +
    plotGSEACompareTheme()
}

plotGSEACompareTheme <- function() {
  plotEvidenceTheme() +
    ggplot2::theme(axis.ticks = ggplot2::element_blank(), axis.line = ggplot2::element_blank())
}
