# Homepage charts share a 420 by 250 point canvas. Drawing coordinates
# are measured from the top edge and converted to grid's upward y axis.

home_style <- list(
  W = 420, H = 250,
  bg = "#0A1D20", panel = "#102A2D", guide = "#1D3D40", base = "#4A6A6D",
  ref = "#C3CFCB", ink = "#F7F2E4", muted = "#93AAAC",
  mint = "#5FE3C3", apricot = "#FFB27C",
  px0 = 150, px1 = 376,
  rowTop = 58, rowBot = 172, axisY = 176, tickY = 199, axTitleY = 225,
  titleY = 32, padX = 20,
  sTitle = 22, sMain = 19, sBody = 16
)

chart_unit <- function(v) grid::unit(v, "native")
chart_y <- function(y) home_style$H - y

draw_chart_text <- function(label, x, y, size, col, face = "plain", hjust = 0, mid = FALSE) {
  if (mid) y <- y + 0.36 * size
  grid::grid.text(label, x = chart_unit(x), y = chart_unit(chart_y(y)), hjust = hjust, vjust = 0,
    gp = grid::gpar(fontsize = size, col = col, fontface = face, fontfamily = "sans"))
}

draw_chart_line <- function(x0, y0, x1, y1, col, lwd = 1, lty = "solid") {
  grid::grid.segments(chart_unit(x0), chart_unit(chart_y(y0)), chart_unit(x1), chart_unit(chart_y(y1)),
    gp = grid::gpar(col = col, lwd = lwd, lty = lty, lineend = "butt"))
}

draw_chart_panel <- function(x0, y0, x1, y1, fill, round = FALSE) {
  args <- list(x = chart_unit(x0), y = chart_unit(chart_y(y0)),
    width = chart_unit(x1 - x0), height = chart_unit(y1 - y0),
    just = c("left", "top"), gp = grid::gpar(fill = fill, col = NA))
  if (round) do.call(grid::grid.roundrect, c(args, list(r = grid::unit(8, "pt"))))
  else do.call(grid::grid.rect, args)
}

draw_chart_point <- function(x, y, shape, r, col, open = FALSE) {
  gp <- grid::gpar(fill = if (open) home_style$panel else col, col = col, lwd = if (open) 2.4 else 1)
  if (shape == "diamond") {
    d <- r * 1.3
    grid::grid.polygon(x = chart_unit(c(x, x + d, x, x - d)),
      y = chart_unit(chart_y(c(y - d, y, y + d, y))), gp = gp)
  } else {
    grid::grid.circle(x = chart_unit(x), y = chart_unit(chart_y(y)), r = chart_unit(r), gp = gp)
  }
}

# Shared frame: canvas, title, raised panel, guides, axis, ticks, axis title.
# Leaves the drawing viewport pushed; callers pop it with on.exit.
draw_chart_frame <- function(title, xmax, tick_lab, axis_title, nband, ref = NULL) {
  L <- home_style
  grid::grid.newpage()
  grid::grid.rect(gp = grid::gpar(fill = L$bg, col = NA))
  grid::pushViewport(grid::viewport(xscale = c(0, L$W), yscale = c(0, L$H)))
  xmap <- function(v) L$px0 + (L$px1 - L$px0) * v / xmax
  h <- (L$rowBot - L$rowTop) / nband

  draw_chart_text(title, L$padX, L$titleY, L$sTitle, L$ink, face = "bold")
  draw_chart_panel(8, 46, L$W - 8, 238, L$panel, round = TRUE)

  ticks <- 0:xmax
  for (i in seq_along(ticks)) {
    draw_chart_line(xmap(ticks[i]), L$rowTop - 4, xmap(ticks[i]), L$axisY,
      if (ticks[i] == 0) L$base else L$guide, lwd = if (ticks[i] == 0) 1.6 else 1)
  }
  if (nband > 1) for (i in seq_len(nband - 1)) {
    draw_chart_line(L$padX, L$rowTop + i * h, L$W - L$padX, L$rowTop + i * h, L$guide, lwd = 1)
  }
  if (!is.null(ref)) {
    draw_chart_line(xmap(ref), L$rowTop - 4, xmap(ref), L$axisY, L$ref, lwd = 1.5, lty = "42")
  }
  draw_chart_line(L$px0, L$axisY, L$px1, L$axisY, L$base, lwd = 1.4)
  for (i in seq_along(ticks)) {
    is_ref <- !is.null(ref) && ticks[i] == ref
    draw_chart_text(tick_lab[i], xmap(ticks[i]), L$tickY, L$sBody,
      if (is_ref) L$ink else L$muted, face = if (is_ref) "bold" else "plain", hjust = 0.5)
  }
  draw_chart_text(axis_title, (L$px0 + L$px1) / 2, L$axTitleY, L$sBody, L$muted, hjust = 0.5)

  list(xmap = xmap, h = h, cy = function(i) L$rowTop + (i - 0.5) * h)
}

group_label <- function(g) {
  g <- gsub("_", " ", g, fixed = TRUE)
  gsub("\\b([a-z])", "\\U\\1", g, perl = TRUE)
}

plot_home_basic <- function(ora) {
  L <- home_style
  d <- as.data.frame(ora, stringsAsFactors = FALSE)
  fold <- as.numeric(d$FoldEnrich)
  cnt <- as.numeric(d$Count)
  n <- nrow(d)
  xmax <- max(3, ceiling(max(fold, na.rm = TRUE)))
  fr <- draw_chart_frame("Pathway enrichment", xmax,
    c("0", paste0(seq_len(xmax), "\u00d7")), "Fold enrichment (\u00d7)", n, ref = 1)
  on.exit(grid::popViewport())

  radius <- 13 * sqrt(cnt / max(cnt))
  for (i in seq_len(n)) {
    cy <- fr$cy(i)
    draw_chart_text(as.character(d$Description[i]), L$padX, cy - 2, L$sBody, L$ink)
    draw_chart_text(sprintf("%d hit%s", as.integer(cnt[i]), if (cnt[i] == 1) "" else "s"),
      L$padX, cy + 17, L$sBody, L$muted)
    draw_chart_line(fr$xmap(0), cy, fr$xmap(fold[i]), cy, L$mint, lwd = 2)
  }
  for (i in seq_len(n)) {
    cy <- fr$cy(i)
    lab <- sprintf("%.2f\u00d7", fold[i])
    w <- nchar(lab) * L$sMain * 0.6 + 8
    xc <- min(max(fr$xmap(fold[i]), L$px0 + w / 2), L$W - 16 - w / 2)
    by <- cy - radius[i] - 5
    draw_chart_panel(xc - w / 2, by - 15, xc + w / 2, by + 4, L$panel)
    draw_chart_text(lab, xc, by, L$sMain, L$ink, face = "bold", hjust = 0.5)
  }
  for (i in seq_len(n)) {
    draw_chart_point(fr$xmap(fold[i]), fr$cy(i), "circle", radius[i], L$mint)
  }
  invisible(NULL)
}

plot_home_pro <- function(results) {
  L <- home_style
  d <- as.data.frame(results, stringsAsFactors = FALSE)
  terms <- unique(as.character(d$term_id))
  groups <- unique(as.character(d$group))
  ng <- length(groups)
  xmax <- max(2, ceiling(max(as.numeric(d$overlap), na.rm = TRUE)))
  fr <- draw_chart_frame("Pathway overlap", xmax, c("0", as.character(seq_len(xmax))),
    "Overlapping genes", length(terms))
  on.exit(grid::popViewport())

  cols <- rep_len(c(L$mint, L$apricot), ng)
  shapes <- rep_len(c("circle", "diamond"), ng)
  gx <- L$padX + max(nchar(terms)) * L$sMain * 0.62 + 12
  sp <- min(28, (fr$h - 8) / ng)

  for (i in seq_along(terms)) {
    cy <- fr$cy(i)
    draw_chart_text(terms[i], L$padX, cy, L$sMain, L$ink, face = "bold", mid = TRUE)
    for (j in seq_len(ng)) {
      yy <- cy + (j - (ng + 1) / 2) * sp
      v <- d$overlap[as.character(d$term_id) == terms[i] & as.character(d$group) == groups[j]]
      if (length(v) == 0) next
      v <- as.numeric(v[1])
      x <- fr$xmap(v)
      r <- 6.5
      draw_chart_text(group_label(groups[j]), gx, yy, L$sBody, cols[j], mid = TRUE)
      if (v > 0) draw_chart_line(fr$xmap(0), yy, x, yy, cols[j], lwd = 2.2)
      draw_chart_point(x, yy, shapes[j], r, cols[j], open = (v == 0))
      off <- if (shapes[j] == "diamond") r * 1.3 + 6 else r + 6
      draw_chart_text(format(v), x + off, yy, L$sMain, L$ink, face = "bold", mid = TRUE)
    }
  }
  invisible(NULL)
}
