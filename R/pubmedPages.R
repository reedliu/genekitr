pubmedCache <- function(cache, key, fetch) {
  if (is.null(cache)) return(fetch())
  path <- file.path(cache, paste0(digest::digest(key, algo = "sha256"), ".rds"))
  previous <- if (file.exists(path)) tryCatch(readRDS(path), error = function(e) NULL)
  if (!is.null(previous)) return(previous)
  result <- fetch()
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  temporary <- tempfile(".pubmed-", tmpdir = cache)
  on.exit(unlink(temporary))
  saveRDS(result, temporary)
  if (!suppressWarnings(file.rename(temporary, path)) && !file.exists(path)) {
    stop("Could not save the PubMed batch for resuming.", call. = FALSE)
  }
  result
}

pubmedAnnualCounts <- function(years, context) {
  year <- suppressWarnings(as.integer(years))
  dated <- year[!is.na(year)]
  annual <- if (length(dated)) seq.int(min(dated), max(dated, as.integer(format(Sys.Date(), "%Y")))) else
    integer()
  counts <- tabulate(match(dated, annual), nbins = length(annual))
  if (anyNA(year)) {
    annual <- c(annual, NA_integer_)
    counts <- c(counts, sum(is.na(year)))
  }
  data.frame(context = rep(context, length(annual)), year = annual, papers = counts)
}

pubmedTrendPlot <- function(trend, gene) {
  if (is.null(trend)) return(NULL)
  data <- trend[!is.na(trend$year), , drop = FALSE]
  if (!nrow(data)) return(NULL)
  current_year <- as.integer(format(Sys.Date(), "%Y"))
  year_breaks <- function(limits) {
    years <- pretty(limits, n = 4L)
    spacing <- max(1, diff(years)[1L] / 2)
    years <- years[years == trunc(years) & abs(years - current_year) >= spacing]
    sort(c(years, current_year))
  }
  p <- ggplot2::ggplot(data, ggplot2::aes(x = .data$year, y = .data$papers)) +
    ggplot2::geom_line(colour = "#1F5D84", linewidth = 0.6) +
    ggplot2::geom_point(colour = "#1F5D84", size = 1.6) +
    ggplot2::expand_limits(x = current_year, y = 0) +
    ggplot2::scale_x_continuous(breaks = year_breaks) +
    ggplot2::scale_y_continuous(breaks = function(limits) {
      counts <- pretty(limits, n = 5L)
      counts[counts >= 0 & counts == trunc(counts)]
    }) +
    ggplot2::labs(title = gene,
                  subtitle = if (length(unique(data$context)) == 1L) data$context[1L],
                  x = "Publication year", y = "PubMed matches") +
    plot_theme()
  if (length(unique(data$context)) > 1L) p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$context))
  p
}
