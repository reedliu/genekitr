# Drafted by Claude; reviewed against the public homepage data.
# Genekitr guide: homepage figures
#   plot_home_basic(ora)    ora:     id, term, hits, fold, adjusted_p
#   plot_home_pro(cohorts)  cohorts: study, pairs, logFC, se, padj, url
# Designed for a 440 x 300 pt device. Each call draws one page and
# invisibly returns the values used to draw it.

home_style <- list(
  width = 440, height = 300,
  left = 14, right = 426,
  title_y = 25, head_y = 58, rule_y = 69, axis_y = 241, foot_y = 289,
  ink = "#202427", muted = "#50585D", rule = "#C5CACD",
  slate = "#47666F", copper = "#A5522A", family = "Arial"
)

# Canvas helpers: x is measured from the left, y from the top, both in points.
home_canvas <- function() {
  s <- home_style
  grid::grid.newpage()
  grid::grid.rect(gp = grid::gpar(fill = "white", col = NA))
  size <- grDevices::dev.size("in") * 72
  k <- min(size / c(s$width, s$height))
  grid::pushViewport(grid::viewport(
    width = grid::unit(s$width * k, "bigpts"),
    height = grid::unit(s$height * k, "bigpts")
  ))

  ux <- function(x) grid::unit(x * k, "bigpts")
  uy <- function(y) grid::unit((s$height - y) * k, "bigpts")
  gp_text <- function(size, col, face) {
    grid::gpar(fontsize = size * k, col = col, fontface = face,
               fontfamily = s$family)
  }

  # y is the text baseline, so rows align with or without descenders.
  text <- function(label, x, y, size = 16, col = s$ink, face = "plain",
                   hjust = 0) {
    grid::grid.text(label, ux(x), uy(y), hjust = hjust, vjust = 0,
                    gp = gp_text(size, col, face))
  }
  width <- function(label, size, face = "plain") {
    g <- grid::textGrob(label, gp = gp_text(size, s$ink, face))
    grid::convertWidth(grid::grobWidth(g), "bigpts", valueOnly = TRUE) / k
  }
  # Mixed-style single line (italic gene symbol, true subscript).
  runs <- function(parts, x, y, hjust = 0) {
    w <- vapply(parts, function(p) width(p$label, p$size, p$face), numeric(1))
    at <- x - hjust * sum(w)
    for (i in seq_along(parts)) {
      p <- parts[[i]]
      text(p$label, at, y + p$drop, p$size, p$col, p$face)
      at <- at + w[i]
    }
  }
  line <- function(x0, y0, x1, y1, col = s$rule, lwd = 1, lty = 1) {
    grid::grid.segments(ux(x0), uy(y0), ux(x1), uy(y1),
                        gp = grid::gpar(col = col, lwd = lwd * k,
                                        lty = lty, lineend = "butt"))
  }
  bar <- function(x0, x1, y, height, fill) {
    grid::grid.rect(ux(x0), uy(y), width = ux(x1 - x0),
                    height = ux(height), just = c("left", "centre"),
                    gp = grid::gpar(fill = fill, col = NA))
  }
  dot <- function(x, y, r, fill) {
    grid::grid.circle(ux(x), uy(y), r = ux(r),
                      gp = grid::gpar(fill = fill, col = fill, lwd = 0.5 * k))
  }
  list(text = text, width = width, runs = runs, line = line,
       bar = bar, dot = dot)
}

home_part <- function(label, size = 16, face = "plain",
                      col = home_style$ink, drop = 0) {
  list(label = label, size = size, face = face, col = col, drop = drop)
}

home_number <- function(x) as.numeric(as.character(x))

plot_home_basic <- function(ora) {
  stopifnot(is.data.frame(ora),
            all(c("id", "term", "hits", "fold", "adjusted_p") %in% names(ora)),
            nrow(ora) == 5L)
  d <- data.frame(
    id = as.character(ora$id),
    term = as.character(ora$term),
    hits = home_number(ora$hits),
    fold = home_number(ora$fold),
    adjusted_p = home_number(ora$adjusted_p),
    stringsAsFactors = FALSE
  )
  # Bars are anchored at 1x, so this layout is for enrichment (fold >= 1).
  stopifnot(all(is.finite(d$hits)), all(is.finite(d$fold)), all(d$fold >= 1))
  d$highlight <- tolower(d$term) == "dna replication"
  d$y <- seq(90, by = 33, length.out = nrow(d))

  s <- home_style
  g <- home_canvas()
  on.exit(grid::popViewport(), add = TRUE)

  hits_x <- 259
  x0 <- 274
  x1 <- 422
  top <- max(6, ceiling(max(d$fold)))
  xpos <- function(v) x0 + (v - 1) / (top - 1) * (x1 - x0)
  axis_y <- s$axis_y

  g$text("Enriched GO terms", s$left, s$title_y, 20, face = "bold")
  g$text("Term", s$left, s$head_y, 16, s$muted)
  g$text("Genes", hits_x, s$head_y, 16, s$muted, hjust = 1)
  g$text("Fold enrichment", x0, s$head_y, 16, s$muted)
  g$line(s$left, s$rule_y, s$right, s$rule_y)

  for (i in seq_len(nrow(d))) {
    hi <- d$highlight[i]
    col <- if (hi) s$copper else s$ink
    face <- if (hi) "bold" else "plain"
    g$text(d$term[i], s$left, d$y[i] + 6, 17, col, face)
    g$text(format(d$hits[i], trim = TRUE), hits_x, d$y[i] + 6, 17, col,
           face, hjust = 1)
    g$bar(x0, xpos(d$fold[i]), d$y[i], 19, if (hi) s$copper else s$slate)
    if (hi) {
      label <- sprintf("%.1f\u00d7", d$fold[i])
      if (xpos(d$fold[i]) - x0 > g$width(label, 16, "bold") + 12) {
        g$text(label, xpos(d$fold[i]) - 5, d$y[i] + 5.8, 16, "white",
               "bold", hjust = 1)
      }
    }
  }

  # Reference line at 1x and the true fold axis.
  g$line(x0, s$rule_y + 6, x0, axis_y + 5, s$ink, 1.3)
  g$line(x0, axis_y, xpos(top), axis_y, s$ink, 1)
  ticks <- unique(c(1, seq(2, top, by = 2)))
  for (v in ticks) {
    g$line(xpos(v), axis_y, xpos(v), axis_y + 5, s$ink, 1)
    g$text(paste0(v, "\u00d7"), xpos(v), axis_y + 21, 16, s$muted,
           hjust = 0.5)
  }
  g$text("Bars start at 1\u00d7 (no enrichment)", s$left, s$foot_y, 16,
         s$muted)

  invisible(d)
}

plot_home_pro <- function(cohorts) {
  stopifnot(is.data.frame(cohorts),
            all(c("study", "pairs", "logFC", "se", "padj", "url") %in%
                  names(cohorts)),
            nrow(cohorts) == 4L)
  d <- data.frame(
    study = as.character(cohorts$study),
    pairs = home_number(cohorts$pairs),
    logFC = home_number(cohorts$logFC),
    se = home_number(cohorts$se),
    padj = home_number(cohorts$padj),
    url = as.character(cohorts$url),
    stringsAsFactors = FALSE
  )
  stopifnot(all(is.finite(d$pairs)), all(is.finite(d$logFC)),
            all(is.finite(d$se)), all(d$se >= 0))
  d$lower <- d$logFC - d$se
  d$upper <- d$logFC + d$se
  d$y <- seq(90, by = 40, length.out = nrow(d))

  s <- home_style
  g <- home_canvas()
  on.exit(grid::popViewport(), add = TRUE)

  signed <- function(v, digits) {
    out <- formatC(abs(v), format = "f", digits = digits)
    paste0(ifelse(v > 0, "+", ifelse(v < 0, "\u2212", "")), out)
  }

  pairs_x <- 153
  x0 <- 174
  x1 <- 360
  lim <- range(c(0, d$lower, d$upper))
  lim <- lim + c(-1, 1) * 0.06 * max(diff(lim), 0.1)
  xpos <- function(v) x0 + (v - lim[1]) / diff(lim) * (x1 - x0)
  ticks <- pretty(lim, n = 4)
  ticks <- ticks[ticks >= lim[1] & ticks <= lim[2]]
  ticks[abs(ticks) < 1e-10] <- 0
  step <- if (length(ticks) > 1L) min(diff(ticks)) else 1
  digits <- if (step > 0) max(0, ceiling(-log10(step) - 1e-8)) else 0L
  axis_y <- s$axis_y

  g$runs(list(
    home_part("UAP1L1", 20, "bold.italic"),
    home_part(" across stomach cohorts", 20, "bold")
  ), s$left, s$title_y)

  g$text("Cohort", s$left, s$head_y, 16, s$muted)
  g$text("Pairs", pairs_x, s$head_y, 16, s$muted, hjust = 1)
  g$runs(list(
    home_part("log", col = s$muted),
    home_part("2", 12, col = s$muted, drop = 3),
    home_part("FC", col = s$muted)
  ), s$right, s$head_y, hjust = 1)
  g$line(s$left, s$rule_y, s$right, s$rule_y)

  # Neutral line goes down first so that the intervals sit on top of it.
  g$line(xpos(0), s$rule_y + 7, xpos(0), axis_y, s$ink, 1.1, lty = 2)

  for (i in seq_len(nrow(d))) {
    y <- d$y[i]
    g$text(d$study[i], s$left, y + 6, 17)
    g$text(format(d$pairs[i], trim = TRUE), pairs_x, y + 6, 17, hjust = 1)
    g$line(xpos(d$lower[i]), y, xpos(d$upper[i]), y, s$slate, 2.2)
    for (end in c(d$lower[i], d$upper[i])) {
      g$line(xpos(end), y - 6.5, xpos(end), y + 6.5, s$slate, 1.6)
    }
    g$dot(xpos(d$logFC[i]), y, 5.2, s$slate)
    g$text(signed(d$logFC[i], 2), s$right, y + 6, 17, hjust = 1)
  }

  g$line(x0, axis_y, x1, axis_y, s$ink, 1)
  for (v in ticks) {
    g$line(xpos(v), axis_y, xpos(v), axis_y + 5, s$ink, 1)
    label <- if (v == 0) "0" else signed(v, digits)
    g$text(label, xpos(v), axis_y + 21, 16, s$muted, hjust = 0.5)
  }
  g$text("Tumor \u2212 non-tumor; whiskers show \u00b11 SE",
         s$left, s$foot_y, 16, s$muted)

  invisible(d)
}
