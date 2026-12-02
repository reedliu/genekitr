pubmedSearchURL <- function() {
  "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
}

pubmedSearchPage <- function(query, size = 1, type = "lite", sort = "relevance", cursor = NULL) {
  order <- switch(sort, relevance = NULL, cited = "CITED desc", date = "FIRST_PDATE desc")
  response <- contextJson(
    pubmedSearchURL(), c(query = query, sort = order, resultType = type,
                        pageSize = size, format = "json", synonym = "false", cursorMark = cursor),
    timeout = if (is.null(cursor)) 20 else 45
  )
  hits <- response$hitCount
  if (length(hits) != 1L || !is.numeric(hits) || !is.finite(hits) ||
      hits < 0 || hits != trunc(hits)) {
    stop("Europe PMC did not return a valid search count.", call. = FALSE)
  }
  response
}

pubmedAllPages <- function(query, type, sort = "relevance", cache = NULL) {
  # Lightweight records carry the year. Smaller core pages limit large abstract responses.
  size <- if (type == "lite") 1000L else 500L
  cursor <- "*"
  seen <- character()
  pages <- list()
  n_records <- 0L
  cached_paths <- character()
  total <- NULL
  version <- NULL
  while (!is.null(cursor)) {
    if (cursor %in% seen) {
      unlink(cached_paths)
      stop("Europe PMC repeated a pagination cursor.", call. = FALSE)
    }
    seen <- c(seen, cursor)
    path <- if (!is.null(cache)) {
      key <- digest::digest(list(query, type, sort, size, cursor), algo = "sha256")
      file.path(cache, paste0(key, ".rds"))
    }
    cached_paths <- c(cached_paths, path)
    page <- if (length(path) && file.exists(path)) {
      tryCatch(readRDS(path), error = function(e) NULL)
    }
    fetched <- is.null(page)
    if (fetched) {
      page <- tryCatch(pubmedSearchPage(query, size, type, sort, cursor),
                       error = function(first) {
        Sys.sleep(1)
        pubmedSearchPage(query, size, type, sort, cursor)
      })
    }
    if (is.null(total)) {
      total <- page$hitCount
      version <- page$version
    }
    if (page$hitCount != total) {
      unlink(cached_paths)
      stop("The number of matching records changed during pagination. Retry the query.",
           call. = FALSE)
    }
    records <- if (type == "core") pubmedRecords(page$resultList$result) else page$resultList$result
    pages[length(pages) + 1L] <- list(records)
    if (is.data.frame(records)) n_records <- n_records + nrow(records)
    cursor <- page$nextCursorMark
    if (is.null(records) || nrow(records) == 0L ||
        n_records >= total) cursor <- NULL
    if (fetched && length(path)) {
      dir.create(cache, showWarnings = FALSE, recursive = TRUE)
      temporary <- tempfile(".page-", tmpdir = cache)
      saveRDS(page, temporary)
      saved <- suppressWarnings(file.rename(temporary, path))
      unlink(temporary)
      if (!saved && !file.exists(path)) stop("Could not save a PubMed page for resuming.")
      message("PubMed export: ", n_records, " / ", total, " records retrieved.")
    }
  }
  papers <- dplyr::bind_rows(pages)
  pmid <- papers$pmid
  if (nrow(papers) && (length(pmid) != nrow(papers) || anyNA(pmid) || anyDuplicated(pmid))) {
    unlink(cached_paths)
    stop("Europe PMC pagination returned missing or repeated PubMed IDs.", call. = FALSE)
  }
  if (nrow(papers) != total) {
    unlink(cached_paths)
    stop("Europe PMC returned ", nrow(papers), " of ", total, " matching papers.",
         call. = FALSE)
  }
  if (type == "lite") {
    papers$year <- if ("pubYear" %in% names(papers)) papers$pubYear else rep(NA_integer_, nrow(papers))
    papers <- papers["year"]
  }
  list(hitCount = total, version = version, papers = papers)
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
  p <- ggplot2::ggplot(data, ggplot2::aes(x = .data$year, y = .data$papers)) +
    ggplot2::geom_line(colour = "#1F5D84", linewidth = 0.6) +
    ggplot2::geom_point(colour = "#1F5D84", size = 1.6) +
    ggplot2::labs(title = gene,
                  subtitle = if (length(unique(data$context)) == 1L) data$context[1L],
                  x = "Publication year", y = "PubMed matches",
                  caption = "The current publication year may be incomplete.") +
    plot_theme()
  if (length(unique(data$context)) > 1L) p <- p + ggplot2::facet_wrap(ggplot2::vars(.data$context))
  p
}
