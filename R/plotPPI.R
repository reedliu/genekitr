#' Plot the evidence behind protein partners
#'
#' @param x Simple table from \code{genPPI()}.
#' @param n Maximum partners per query gene. Use \code{Inf} to show all.
#' @return A ggplot ordered by number of distinct PubMed IDs. The marker
#'   indicates the most specific source evidence, and labels report curated
#'   record counts. Separate panels display multiple query genes.
#' @seealso \code{genPPI()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/ppi.html#plotppi}{Online function guide}
#' @examples
#' \dontrun{
#' plotPPI(genPPI("CD274"), n = 10)
#' }
#' @export
plotPPI <- function(x, n = 15L) {
  org <- attr(x, "org")
  if (!is.data.frame(x)) stop("`x` must be a data frame.", call. = FALSE)
  need <- c("gene", "partner", "evidence", "studies", "records")
  miss <- setdiff(need, names(x))
  if (length(miss) > 0L) {
    stop("`x` is missing required column(s): ", paste(miss, collapse = ", "),
         call. = FALSE)
  }
  if (nrow(x) == 0L) stop("`x` has no rows to plot.", call. = FALSE)
  if (!(is.numeric(n) && !is.complex(n) && length(n) == 1L && !is.na(n) && n >= 1 &&
        (is.infinite(n) || n == floor(n)))) {
    stop("`n` must be a single positive whole number or Inf.", call. = FALSE)
  }

  num <- function(v, nm) {
    out <- suppressWarnings(as.numeric(as.character(v)))
    bad <- is.na(out) & !is.na(v)
    if (any(bad) || any(!is.finite(out[!is.na(out)]) | out[!is.na(out)] < 0) ||
        any(out != floor(out), na.rm = TRUE)) {
      stop("`", nm, "` must contain non-negative whole numbers.", call. = FALSE)
    }
    out
  }

  ev_levels <- c("Direct interaction", "Physical association", "Association")
  d <- data.frame(
    gene     = as.character(x$gene),
    partner  = as.character(x$partner),
    evidence = as.character(x$evidence),
    studies  = num(x$studies, "studies"),
    records  = num(x$records, "records"),
    stringsAsFactors = FALSE
  )
  if (anyNA(d$gene) || anyNA(d$partner) || anyNA(d$evidence) ||
      anyNA(d$studies)) {
    stop("`gene`, `partner`, `evidence` and `studies` must not contain NA.",
         call. = FALSE)
  }
  if (!all(d$evidence %in% ev_levels)) {
    stop("`evidence` must be one of: ", paste(ev_levels, collapse = ", "),
         call. = FALSE)
  }
  if (anyDuplicated(d[, c("gene", "partner")]) > 0L) {
    stop("Duplicated gene-partner pairs found in `x`.", call. = FALSE)
  }
  d$evidence <- factor(d$evidence, levels = ev_levels)


  rec_o <- ifelse(is.na(d$records), -1, d$records)
  ord <- order(d$gene, -d$studies, -rec_o, as.integer(d$evidence), d$partner,
               method = "radix")
  d <- d[ord, , drop = FALSE]
  d$rank <- stats::ave(seq_len(nrow(d)), d$gene, FUN = seq_along)
  if (is.finite(n)) d <- d[d$rank <= n, , drop = FALSE]

  genes <- unique(d$gene)
  d$gene_f <- factor(d$gene, levels = genes)
  multi <- length(genes) > 1L

  d$key <- paste(d$gene, d$partner, sep = "\r")
  d$key <- factor(d$key, levels = rev(d$key))  # rank 1 at top

  rec_txt <- ifelse(is.na(d$records), "records n/a",
                    paste0(format(d$records, scientific = FALSE, trim = TRUE),
                           ifelse(d$records == 1, " record", " records")))
  d$lab <- ifelse(d$studies == 0, paste0("0 PMIDs, ", rec_txt), rec_txt)

  xmax <- max(1, d$studies)
  nudge <- 0.025 * xmax


  ev_cols   <- c("Direct interaction" = "#1F3A5F",
                 "Physical association" = "#B8860B",
                 "Association" = "#8C8C8C")
  ev_shapes <- c("Direct interaction" = 16,
                 "Physical association" = 15,
                 "Association" = 17)


  title <- if (multi) "Interaction evidence overview" else
    paste("Interaction evidence for", genes[1L])
  scope <- if (is.finite(n) && nrow(x) > nrow(d)) {
    paste0("Top ", max(d$rank), " partners by PubMed study count")
  } else {
    "All partners ranked by PubMed study count"
  }
  subtitle <- if (!is.null(org) && length(org) == 1L && !is.na(org)) {
    paste0(tools::toTitleCase(org), " | ", scope)
  } else scope
  caption <- paste(
    "Studies count unique PubMed IDs across sources.",
    "Labels give curated record counts for each pair.",
    sep = "\n"
  )

  p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$studies, y = .data$key)) +
    ggplot2::geom_segment(
      ggplot2::aes(x = 0, xend = .data$studies, yend = .data$key),
      colour = "grey85", linewidth = 0.3
    ) +
    ggplot2::geom_point(
      ggplot2::aes(colour = .data$evidence, shape = .data$evidence),
      size = 2.8
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$lab),
      hjust = 0, nudge_x = nudge, size = 2.6, colour = "grey30"
    ) +
    ggplot2::scale_x_continuous(
      limits = c(0, NA),
      breaks = function(lim) {
        b <- pretty(c(0, lim[2L]))
        b[b == round(b)]
      },
      expand = ggplot2::expansion(mult = c(0.02, 0.35))
    ) +
    ggplot2::scale_y_discrete(
      labels = function(k) sub("^[^\r]*\r", "", k)
    ) +
    ggplot2::scale_colour_manual(
      name = NULL, values = ev_cols,
      breaks = intersect(ev_levels, d$evidence)
    ) +
    ggplot2::scale_shape_manual(
      name = NULL, values = ev_shapes,
      breaks = intersect(ev_levels, d$evidence)
    ) +
    ggplot2::labs(
      title = title, subtitle = subtitle, caption = caption,
      x = "Distinct PubMed studies (PMIDs)", y = NULL
    ) +
    plotEvidenceTheme() +
    ggplot2::theme(
      plot.background   = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background  = ggplot2::element_rect(fill = "white", colour = NA),
      panel.grid.minor  = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      legend.position   = "bottom",
      legend.background = ggplot2::element_rect(fill = "white", colour = NA),
      legend.key        = ggplot2::element_rect(fill = "white", colour = NA),
      strip.background  = ggplot2::element_rect(fill = "white", colour = NA),
      strip.text        = ggplot2::element_text(face = "bold", hjust = 0),
      plot.title.position = "plot",
      plot.caption.position = "plot",
      plot.caption      = ggplot2::element_text(hjust = 0, colour = "grey30")
    )

  if (multi) {
    p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$gene_f), ncol = 1L,
                                 scales = "free_y")
  }
  p
}
