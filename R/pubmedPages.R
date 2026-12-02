pubmedSearchURL <- function() {
  "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
}

pubmedSearchPage <- function(query, size = 1, type = "lite", sort = "relevance", cursor = NULL) {
  parameters <- pubmedSearchParameters(query, size, type, sort, cursor)
  response <- contextJson(pubmedSearchURL(), parameters, timeout = if (is.null(cursor)) 20 else 45)
  pubmedCheckPage(response)
}

pubmedSearchParameters <- function(query, size = 1, type = "lite", sort = "relevance",
                                   cursor = NULL) {
  order <- switch(sort, relevance = NULL, cited = "CITED desc", date = "FIRST_PDATE desc")
  c(query = query, sort = order, resultType = type, pageSize = size, format = "json",
    synonym = "false", cursorMark = cursor)
}

pubmedCheckPage <- function(response) {
  hits <- response$hitCount
  if (length(hits) != 1L || !is.numeric(hits) || !is.finite(hits) ||
      hits < 0 || hits != trunc(hits)) {
    stop("Europe PMC did not return a valid search count.", call. = FALSE)
  }
  response
}

pubmedInitialPages <- function(requests, progress) {
  pool <- curl::new_pool(total_con = length(requests), host_con = length(requests))
  pages <- vector("list", length(requests))
  names(pages) <- names(requests)
  completed <- 0L
  handles <- lapply(seq_along(requests), function(i) {
    parameters <- do.call(pubmedSearchParameters, requests[[i]])
    timeout <- if (names(requests)[i] == "annual") 30 else 20
    handle <- curl::new_handle(url = contextQueryURL(pubmedSearchURL(), parameters),
                               connecttimeout = 5, timeout = timeout)
    record <- function(page) {
      pages[[i]] <<- page
      completed <<- completed + 1L
    }
    curl::multi_add(handle, pool = pool, done = function(response) {
      record(tryCatch(pubmedCheckPage(contextJsonResponse(response)), error = identity))
    }, fail = function(reason) record(simpleError(as.character(reason))))
    handle
  })
  on.exit(lapply(handles, curl::multi_cancel))
  last_update <- proc.time()[["elapsed"]]
  while (completed < length(requests)) {
    running <- curl::multi_run(timeout = 1, pool = pool)
    now <- proc.time()[["elapsed"]]
    if (running$pending && now - last_update >= 5) {
      progress(completed, " / ", length(requests), " requests finished. Waiting for Europe PMC.")
      last_update <- now
    }
    if (!running$pending) break
  }
  pages
}

pubmedAllPages <- function(query, type, sort = "relevance", cache = NULL, first = NULL,
                           progress = function(...) NULL) {
  # Lightweight records carry the year. Smaller core pages limit large abstract responses.
  size <- if (type == "lite") 1000L else 500L
  cursor <- "*"
  seen <- character()
  pages <- list()
  n_records <- 0L
  cached_paths <- character()
  fetched_seconds <- 0
  fetched_records <- 0L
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
    page <- if (identical(cursor, "*") && !is.null(first)) {
      first
    } else if (length(path) && file.exists(path)) {
      tryCatch(readRDS(path), error = function(e) NULL)
    }
    fetched <- is.null(page)
    if (fetched) {
      progress("Requesting page ", length(seen), ".")
      request_started <- proc.time()[["elapsed"]]
      page <- tryCatch(pubmedSearchPage(query, size, type, sort, cursor),
                       error = function(error) {
        progress("Page ", length(seen), " failed. Retrying once.")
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
    if (is.data.frame(records)) {
      n_records <- n_records + nrow(records)
      if (fetched) {
        fetched_seconds <- fetched_seconds + proc.time()[["elapsed"]] - request_started
        fetched_records <- fetched_records + nrow(records)
      }
    }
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
    }
    if (length(path) || !is.null(cursor)) {
      remaining <- if (fetched_records > 0L && n_records < total) {
        estimate <- fetched_seconds * (total - n_records) / fetched_records
        paste0(" About ", max(1L, ceiling(estimate)),
               " s remaining at the current rate.")
      }
      progress(n_records, " / ", total, " records retrieved.", remaining)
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
