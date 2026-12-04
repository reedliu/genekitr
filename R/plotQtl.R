#' Plot genotype expression, tissue eQTL effects and mouse linkage peaks
#'
#' Draw a figure from a \code{genQtl()} result.
#' @param x A data frame returned by \code{genQtl()} for one gene.
#' @param type Use \code{"genotype"} for expression by genotype,
#'   \code{"effect"} for tissue effects, \code{"locus"} for regional
#'   associations, or \code{"peak"} for mouse linkage peaks. The default
#'   follows the input table.
#' @return A ggplot object that can be styled or saved with \code{ggsave()}.
#' @details Effect plots show reported normalized effect sizes relative to the
#'   reference allele. GTEx summary results used here provide point estimates.
#'   Regional plots require \code{output = "full"} or \code{"compare"} and
#'   display the significant associations returned by the query. Use
#'   \code{n = Inf} to plot all reported associations for the selected tissues.
#'   For genotype plots, use \code{genQtl(..., output = "genotype")}.
#'   Points show individual normalized GTEx expression observations. Boxes
#'   show the median and middle 50\%, with 1.5 IQR whiskers. Group counts
#'   are shown per tissue. Mouse plots show one reported peak per transcript.
#' @seealso \code{\link{genQtl}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#plotqtl}{Online function guide}
#' @examples
#' \donttest{
#' x <- genQtl("FADS1", c("Liver", "Whole Blood"), rsid = "rs174546",
#'             output = "genotype")
#' plotQtl(x)
#' plotQtl(genQtl("Fads1", "Liver", org = "mouse"))
#' }
#' @export
plotQtl <- function(x, type = NULL) {
  if (!is.data.frame(x) || !nrow(x) || !all(c("gene", "tissue") %in% names(x)) ||
      anyNA(x$gene) || length(unique(x$gene)) != 1L) {
    stop("Supply a genQtl() result for one gene.", call. = FALSE)
  }
  genotype <- all(c("genotype", "dosage", "expression") %in% names(x))
  choices <- if (genotype) "genotype" else if ("lrs" %in% names(x)) "peak" else c("effect", "locus")
  type <- if (is.null(type)) choices[1L] else match.arg(type, choices)
  title <- unique(x$gene)
  blue <- "#2166AC"
  red <- "#B34F28"
  if (type == "genotype") {
    p <- plotQtlGenotypes(x, title)
  } else if (type == "peak") {
    if (!all(c("transcript", "peak_marker", "lrs") %in% names(x))) {
      stop("Supply a mouse genQtl() result.", call. = FALSE)
    }
    locations <- c(same_chromosome = "Same chromosome",
                   different_chromosomes = "Different chromosome",
                   chromosome_unavailable = "Chromosome unavailable",
                   no_peak_reported = "No peak reported")
    x$location_label <- if ("peak_location" %in% names(x)) {
      unname(locations[x$peak_location])
    } else {
      rep("Chromosome unavailable", nrow(x))
    }
    x$row_label <- factor(x$transcript, levels = rev(unique(x$transcript)))
    keep <- is.finite(x$lrs)
    p <- ggplot2::ggplot(x, ggplot2::aes(y = .data$row_label)) +
      ggplot2::geom_blank(ggplot2::aes(x = 0)) +
      ggplot2::geom_segment(data = x[keep, ],
        ggplot2::aes(x = 0, xend = .data$lrs, yend = .data$row_label),
        colour = "#BCC9D3", linewidth = 0.65) +
      ggplot2::geom_point(data = x[keep, ],
        ggplot2::aes(x = .data$lrs, shape = .data$location_label, colour = .data$location_label),
        size = 2.7) +
      ggplot2::geom_text(data = x[!keep, ], ggplot2::aes(x = 0, label = "No peak reported"),
                         hjust = 0, colour = "#595959", size = 2.8) +
      ggplot2::scale_colour_manual(NULL, values = c("Same chromosome" = blue,
        "Different chromosome" = red, "Chromosome unavailable" = "#666666")) +
      ggplot2::scale_shape_manual(NULL, values = c("Same chromosome" = 16,
        "Different chromosome" = 17, "Chromosome unavailable" = 15)) +
      ggplot2::labs(title = title, subtitle = "GeneNetwork BXD liver \u00b7 chow diet",
                    x = "Reported peak LRS", y = "Transcript")
  } else {
    if (!all(c("rsid", "effect_allele", "nes", "p") %in% names(x))) {
      stop("Supply a human genQtl() result.", call. = FALSE)
    }
    x$direction <- ifelse(x$nes > 0, "Positive", ifelse(x$nes < 0, "Negative", "Zero"))
    if (type == "locus") {
      if (!"variant" %in% names(x)) stop("Use full genQtl() output for a regional plot.", call. = FALSE)
      x <- x[is.finite(x$p) & x$p >= 0 & x$p <= 1 & !is.na(x$variant), , drop = FALSE]
      if (!nrow(x)) stop("No reported associations are available for a regional plot.", call. = FALSE)
      variant <- strsplit(x$variant, "_", fixed = TRUE)
      chr <- unique(vapply(variant, "[", character(1L), 1L))
      x$position_mb <- suppressWarnings(as.numeric(vapply(variant, "[", character(1L), 2L))) / 1e6
      if (length(chr) != 1L || any(!is.finite(x$position_mb))) {
        stop("A regional plot requires valid positions on one chromosome.", call. = FALSE)
      }
      x$significance <- -log10(pmax(x$p, .Machine$double.xmin))
      x$tissue <- factor(x$tissue, levels = unique(x$tissue))
      caption <- if (any(x$p == 0)) "Reported P = 0 values are shown at the numeric floor." else NULL
      p <- ggplot2::ggplot(x, ggplot2::aes(.data$position_mb, .data$significance)) +
        ggplot2::geom_point(ggplot2::aes(colour = .data$direction, shape = .data$direction),
                            size = 1.8, alpha = 0.85) +
        ggplot2::facet_grid(rows = ggplot2::vars(.data$tissue)) +
        ggplot2::labs(title = title, subtitle = "GTEx v8 \u00b7 reported significant cis-eQTLs",
                      x = paste0(chr, " position (Mb, GRCh38)"), y = expression(-log[10](italic(P))),
                      caption = caption)
    } else {
      identifier <- x$variant %||% x$rsid
      label <- ifelse(is.na(x$rsid), identifier, x$rsid)
      label[is.na(label)] <- "No variant listed"
      allele <- if (!"ref" %in% names(x)) x$effect_allele else
        ifelse(is.na(x$ref), x$effect_allele, paste0(x$ref, " \u2192 ", x$effect_allele))
      x$variant_label <- ifelse(is.na(allele), label, paste0(label, "  (", allele, ")"))
      label_keys <- unique(data.frame(label = x$variant_label, id = identifier))
      duplicate_labels <- x$variant_label %in% label_keys$label[duplicated(label_keys$label)]
      x$variant_label[duplicate_labels] <- identifier[duplicate_labels]
      if (anyDuplicated(x[c("tissue", "variant_label")])) {
        stop("Use full genQtl() output to distinguish variant alleles.", call. = FALSE)
      }
      x$variant_label <- factor(x$variant_label, levels = unique(x$variant_label))
      x$tissue <- factor(x$tissue, levels = rev(unique(x$tissue)))
      keep <- is.finite(x$nes)
      subtitle <- if (nlevels(x$variant_label) == 1L) {
        paste0("GTEx v8 \u00b7 ", levels(x$variant_label))
      } else "GTEx v8 \u00b7 effect by tissue"
      p <- ggplot2::ggplot(x, ggplot2::aes(y = .data$tissue)) +
        ggplot2::geom_vline(xintercept = 0, colour = "#A1AAB3", linewidth = 0.42) +
        ggplot2::geom_segment(data = x[keep, ],
          ggplot2::aes(x = 0, xend = .data$nes, yend = .data$tissue, colour = .data$direction),
          linewidth = 0.8) +
        ggplot2::geom_point(data = x[keep, ],
          ggplot2::aes(x = .data$nes, colour = .data$direction, shape = .data$direction), size = 2.7) +
        ggplot2::geom_label(data = x[!keep, ],
          ggplot2::aes(x = 0, label = "No significant record"), colour = "#595959",
          fill = "white", linewidth = 0, size = 2.6) +
        ggplot2::labs(title = title, subtitle = subtitle,
                      x = "Normalized effect size (ALT relative to REF)", y = NULL)
      if (nlevels(x$variant_label) > 1L) {
        p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$variant_label), ncol = 2L)
      }
    }
    p <- p +
      ggplot2::scale_colour_manual(NULL, values = c(Negative = red, Positive = blue, Zero = "#555555")) +
      ggplot2::scale_shape_manual(NULL, values = c(Negative = 17, Positive = 16, Zero = 15))
  }
  p + ggplot2::theme_classic(base_size = 10, base_family = "sans") +
    ggplot2::theme(
      axis.line = ggplot2::element_line(colour = "#27333D", linewidth = 0.35),
      axis.ticks = ggplot2::element_line(colour = "#27333D", linewidth = 0.3),
      axis.text = ggplot2::element_text(colour = "#27333D"),
      axis.ticks.y = if (type == "locus") ggplot2::element_line(linewidth = 0.3) else ggplot2::element_blank(),
      panel.grid.major.x = if (type == "genotype") ggplot2::element_blank() else
        ggplot2::element_line(colour = "#E3E8EC", linewidth = 0.26),
      plot.title = ggplot2::element_text(size = 13, face = "bold", colour = "#152331"),
      plot.subtitle = ggplot2::element_text(size = 9, colour = "#4D6173", margin = ggplot2::margin(b = 8)),
      strip.background = ggplot2::element_rect(fill = "#ECF2F6", colour = NA),
      strip.text = ggplot2::element_text(face = "bold", colour = "#27333D"),
      legend.position = "top", legend.justification = "left",
      plot.margin = ggplot2::margin(9, 13, 8, 10)
    )
}

plotQtlGenotypes <- function(x, title) {
  if (!"rsid" %in% names(x) || anyNA(x$rsid) || length(unique(x$rsid)) != 1L ||
      anyNA(x$tissue) || anyNA(x$genotype) || !all(x$dosage %in% 0:2) ||
      !is.numeric(x$expression) || any(!is.finite(x$expression))) {
    stop("Supply genotype expression from genQtl() for one variant.", call. = FALSE)
  }
  genotype_levels <- unique(x$genotype[order(x$dosage)])
  x$genotype <- factor(x$genotype, levels = genotype_levels)
  x$tissue <- factor(x$tissue, levels = unique(x$tissue))
  x <- x[order(x$tissue, x$dosage, x$expression), , drop = FALSE]
  counts <- as.data.frame(table(x$tissue, x$genotype), responseName = "n")
  names(counts)[1:2] <- c("tissue", "genotype")
  counts$label <- paste0("n = ", counts$n)
  subtitle <- paste("GTEx v8 \u00b7", unique(x$rsid))
  if (nlevels(x$tissue) == 1L) subtitle <- paste(subtitle, "\u00b7", levels(x$tissue))
  p <- ggplot2::ggplot(x, ggplot2::aes(.data$genotype, .data$expression)) +
    ggplot2::geom_point(colour = "#175573", size = 0.9, alpha = 0.35,
                       position = ggplot2::position_jitter(width = 0.17, height = 0, seed = 19)) +
    ggplot2::geom_boxplot(width = 0.46, outlier.shape = NA, fill = NA,
                         colour = "#192A35", linewidth = 0.4) +
    ggplot2::geom_text(data = counts, ggplot2::aes(.data$genotype, y = Inf, label = .data$label),
                      inherit.aes = FALSE, vjust = 1.65, colour = "#405665", size = 2.8) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.13))) +
    ggplot2::labs(title = title, subtitle = subtitle,
                  x = "Genotype", y = "Normalized expression")
  if (nlevels(x$tissue) > 1L) p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$tissue))
  p
}
