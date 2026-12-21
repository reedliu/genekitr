#' Plot reported gene-disease associations
#'
#' @param x A data frame returned by \code{genDis()}. The forest plot uses
#'   \code{output = "full"}.
#' @param type Use \code{"matrix"} for a phenotype-by-project overview or
#'   \code{"forest"} for reported odds ratios and their intervals.
#' @param disease Optional phenotype name or ID present in \code{x}.
#'   The forest plot requires one gene and one phenotype after filtering.
#' @param n Maximum number of phenotypes per gene in the matrix. Rows are
#'   ranked by the number of projects reporting a result, then by input
#'   order for ties. Use \code{Inf} to show every phenotype.
#' @return A ggplot object. Its \code{data} contains the cells or effect rows
#'   used for plotting. Export at the intended dimensions with
#'   \code{ggplot2::ggsave()}.
#' @details In the matrix, a filled circle indicates a reported association
#'   and an open circle indicates no report in the supplied table. One
#'   project can report several analyses, and separate projects may share
#'   participants. In the forest plot, each point and interval retains the
#'   reported study and analysis. The plot includes finite positive odds
#'   ratios with complete intervals. Review the variant set, cohort and
#'   ancestry before comparing effects. Use evidence from the same source
#'   and analysis type for a like-for-like plot. ClinGen classifications
#'   and modes of inheritance are available in the underlying
#'   \code{genDis()} table.
#' @seealso \code{\link{genDis}()}, \code{\link{plotGwas}()}\cr
#'   \href{https://reedliu.github.io/genekitr/variants.html#plotdis}{Online function guide}
#' @examples
#' \dontrun{
#' x <- genDis("GIGYF1", source = "opentargets", output = "full")
#' plotDis(x, n = Inf)
#' plotDis(x, type = "forest", disease = "MONDO_0005148")
#' }
#' @export
plotDis <- function(x, type = c("matrix", "forest"), disease = NULL, n = 20L) {
  type <- match.arg(type)
  required <- c("gene", "disease", "disease_id", "study")
  if (!is.data.frame(x) || !all(required %in% names(x))) {
    stop("Supply an association table from genDis().", call. = FALSE)
  }
  if (!nrow(x)) stop("There are no reported associations to plot.", call. = FALSE)
  if (!is.null(disease)) {
    disease <- disInput(disease, "disease")
    if (length(disease) != 1L) stop("Supply one disease name or ID.", call. = FALSE)
    ids <- disDiseaseIds(disease, unique(x[c("disease", "disease_id")]), x)
    x <- x[x$disease_id %in% ids, , drop = FALSE]
  }
  x$study <- as.character(x$study)
  x$study[is.na(x$study) | !nzchar(x$study)] <- "Unspecified project"
  if (type == "forest") return(plotDisForest(x))
  if (!is.numeric(n) || is.complex(n) || length(n) != 1L || is.na(n) || n < 1 || n != floor(n)) {
    stop("'n' must be a positive integer or Inf.", call. = FALSE)
  }
  plotDisMatrix(x, n)
}

plotDisNames <- function(x) {
  groups <- split(as.character(x$disease), x$disease_id)
  vapply(groups, function(labels) {
    labels <- unique(labels[!is.na(labels) & nzchar(trimws(labels))])
    labels <- sub("^.*#", "", labels)
    labels <- sub("^[A-Z][0-9]{2}(-[A-Z][0-9]{2})? +", "", labels)
    labels <- sub(" \\([0-9]+\\)$", "", labels)
    plain <- labels[!grepl("^Date |^[0-9]+\\.| \\(", labels)]
    if (length(plain)) labels <- plain
    if (!length(labels)) return("")
    labels[which.min(nchar(labels))]
  }, character(1L))
}

plotDisMatrix <- function(x, n) {
  name <- plotDisNames(x)
  cells <- dplyr::count(x, .data$gene, .data$disease_id, .data$study, name = "records")
  rows <- unique(x[c("gene", "disease_id")])
  rows$key <- paste(rows$gene, rows$disease_id)
  projects <- table(paste(cells$gene, cells$disease_id))
  rows <- rows[order(-as.integer(projects[rows$key])), , drop = FALSE]
  genes <- unique(x$gene)
  rows <- dplyr::slice_head(rows, n = min(n, nrow(rows)), by = "gene")
  rows$disease <- unname(name[rows$disease_id])
  rows$disease[!nzchar(rows$disease)] <- rows$disease_id[!nzchar(rows$disease)]
  names_by_id <- unique(rows[c("disease_id", "disease")])
  collisions <- names_by_id$disease[duplicated(names_by_id$disease)]
  label_ids <- rows$disease %in% collisions
  rows$disease[label_ids] <- paste0(rows$disease[label_ids], " (", rows$disease_id[label_ids], ")")
  labels <- stats::setNames(stringr::str_wrap(rows$disease, width = 38), rows$key)
  studies <- unique(x$study)
  short <- c("AstraZeneca PheWAS Portal" = "AstraZeneca\nPheWAS",
             "CVDI Human Disease Portal" = "CVDI",
             "BRaVa Consortium" = "BRaVa", "REGENERON" = "Regeneron",
             "Autism Sequencing Consortium" = "Autism Seq.\nConsortium")
  headings <- stringr::str_wrap(studies, width = 13)
  headings[studies %in% names(short)] <- short[studies[studies %in% names(short)]]
  grid <- rows[rep(seq_len(nrow(rows)), each = length(studies)), , drop = FALSE]
  grid$study <- rep(studies, nrow(rows))
  grid <- dplyr::left_join(grid, cells, by = c("gene", "disease_id", "study"))
  grid$records[is.na(grid$records)] <- 0L
  grid$reported <- grid$records > 0L
  grid$key <- factor(grid$key, levels = rev(rows$key))
  grid$gene <- factor(grid$gene, levels = genes)
  grid$study <- factor(grid$study, levels = studies)
  title <- if (length(genes) == 1L) paste(genes, "across cohort studies") else "Gene-disease evidence across cohort studies"
  p <- ggplot2::ggplot(grid, ggplot2::aes(.data$study, .data$key)) +
    ggplot2::geom_point(ggplot2::aes(fill = .data$reported, colour = .data$reported),
                       shape = 21, size = 2.9, stroke = 0.44, show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = c("FALSE" = "white", "TRUE" = "#285E76")) +
    ggplot2::scale_colour_manual(values = c("FALSE" = "#B6C3CA", "TRUE" = "#285E76")) +
    ggplot2::scale_y_discrete(labels = labels) +
    ggplot2::scale_x_discrete(position = "top", labels = stats::setNames(headings, studies)) +
    ggplot2::labs(title = title, x = NULL, y = NULL,
                  caption = paste("Filled circles indicate a report. Open circles indicate no record in the supplied table.",
                                  "Projects may share participants.", sep = "\n")) +
    plotEvidenceTheme() +
    ggplot2::theme(axis.line = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(face = "bold", margin = ggplot2::margin(b = 6)),
                   axis.text.y = ggplot2::element_text(margin = ggplot2::margin(r = 6)),
                   panel.grid.major.y = ggplot2::element_line(colour = "#E5ECEF", linewidth = 0.27),
                   plot.title.position = "plot", plot.caption.position = "plot",
                   plot.caption = ggplot2::element_text(hjust = 0, lineheight = 1.15))
  if (length(genes) > 1L) p <- p + ggplot2::facet_wrap(~gene, scales = "free_y", ncol = 1)
  p
}

plotDisForest <- function(x) {
  required <- c("effect_type", "effect", "ci_lower", "ci_upper", "variant_set",
                "cohort", "ancestry", "cases")
  if (!all(required %in% names(x))) {
    stop("Run genDis(..., output = 'full') for a forest plot.", call. = FALSE)
  }
  if (length(unique(x$gene)) != 1L || length(unique(x$disease_id)) != 1L) {
    stop("Supply one gene and one phenotype for a forest plot. Select a phenotype with 'disease'.",
         call. = FALSE)
  }
  total <- nrow(x)
  disease <- unname(plotDisNames(x)[1L])
  keep <- x$effect_type %in% "OR" & is.finite(x$effect) &
    is.finite(x$ci_lower) & is.finite(x$ci_upper) &
    x$ci_lower > 0 & x$ci_lower <= x$effect & x$effect <= x$ci_upper
  x <- x[keep, , drop = FALSE]
  if (!nrow(x)) stop("No reported odds ratios have complete, valid intervals.", call. = FALSE)
  x$row <- rev(seq_len(nrow(x)))
  labels <- vapply(seq_len(nrow(x)), function(i) {
    model <- c(x$variant_set[i], x$cohort[i], x$ancestry[i])
    model <- model[!is.na(model) & nzchar(model)]
    if (!is.na(x$cases[i])) model <- c(model, paste(format(x$cases[i], big.mark = ","), "cases"))
    paste(c(x$study[i], stringr::str_wrap(paste(model, collapse = " | "), width = 43)),
          collapse = "\n")
  }, character(1L))
  note <- paste(nrow(x), "of", total, "records have a reported OR and complete interval.",
                "Studies may share participants.")
  ggplot2::ggplot(x, ggplot2::aes(.data$effect, .data$row)) +
    ggplot2::geom_vline(xintercept = 1, colour = "#8A969F", linetype = 2, linewidth = 0.45) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$ci_lower, xend = .data$ci_upper, yend = .data$row),
                          colour = "#285E76", linewidth = 0.68) +
    ggplot2::geom_point(colour = "#285E76", size = 2.5) +
    ggplot2::scale_x_log10(limits = range(c(1, x$ci_lower, x$ci_upper))) +
    ggplot2::scale_y_continuous(breaks = x$row, labels = labels) +
    ggplot2::labs(title = paste(unique(x$gene), "and", disease),
                  x = "Reported odds ratio (log scale)", y = NULL,
                  caption = stringr::str_wrap(note, width = 85)) +
    plotEvidenceTheme() +
    ggplot2::theme(axis.ticks.y = ggplot2::element_blank(),
                   axis.text.y = ggplot2::element_text(lineheight = 0.95, margin = ggplot2::margin(r = 6)),
                   plot.title.position = "plot", plot.caption.position = "plot",
                   plot.caption = ggplot2::element_text(hjust = 0))
}
