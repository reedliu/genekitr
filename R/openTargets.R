otEndpoint <- "https://api.platform.opentargets.org/graphql"

otQuote <- function(text) {
  as.character(jsonlite::toJSON(text, auto_unbox = TRUE))
}

otClient <- function() {
  release <- NULL
  function(query = NULL) {
    if (is.null(query)) {
      return(list(source = "Open Targets Platform", release = release,
                  url = otEndpoint, retrieved = format(Sys.time(), tz = "UTC", usetz = TRUE)))
    }
    body <- jsonlite::toJSON(list(query = paste0("{ meta { dataVersion { year month } } ", query, " }")),
                             auto_unbox = TRUE)
    for (attempt in seq_len(2)) {
      handle <- curl::new_handle(postfields = body, connecttimeout = 5, timeout = 25,
                                 accept_encoding = "", httpheader = c("Content-Type: application/json"))
      response <- tryCatch(curl::curl_fetch_memory(otEndpoint, handle), error = identity)
      if (!inherits(response, "error") &&
          !response$status_code %in% c(408L, 500L, 502L, 503L, 504L)) break
    }
    if (inherits(response, "error")) {
      stop("Open Targets request failed. ", conditionMessage(response), call. = FALSE)
    }
    if (response$status_code != 200L) {
      stop("Open Targets returned HTTP ", response$status_code, ".", call. = FALSE)
    }
    result <- jsonlite::fromJSON(rawToChar(response$content), simplifyVector = FALSE)
    if (length(result$errors)) {
      issues <- vapply(result$errors, function(x) x$message %||% "Unknown error", character(1))
      stop("Open Targets could not complete the query. ", paste(issues, collapse = " | "), call. = FALSE)
    }
    version <- result$data$meta$dataVersion
    if (is.null(version$year) || is.null(version$month)) {
      stop("Open Targets returned no data release.", call. = FALSE)
    }
    current <- paste(version$year, version$month, sep = ".")
    if (!is.null(release) && release != current) {
      stop("The Open Targets release changed during the query. Run it again.", call. = FALSE)
    }
    release <<- current
    result$data
  }
}

otPages <- function(fetch, n = Inf) {
  page <- 0L
  size <- as.integer(min(100, n))
  rows <- list()
  repeat {
    response <- fetch(page, size)
    if (is.null(response)) {
      if (page > 0L) stop("An Open Targets record vanished during the query.", call. = FALSE)
      return(list(rows = rows, count = 0L, found = FALSE))
    }
    count <- response$count
    if (is.null(count) || !is.list(response$rows) || count < 0 ||
        (page > 0L && count != expected) ||
        length(response$rows) != min(size, count - page * size)) {
      stop("Open Targets returned an incomplete page. Run the query again.", call. = FALSE)
    }
    expected <- count
    rows <- c(rows, response$rows)
    if (length(rows) >= min(n, count)) break
    page <- page + 1L
  }
  list(rows = utils::head(rows, min(n, count)), count = count, found = TRUE)
}

otTake <- function(record, field, default = NA_character_) {
  record[[field]] %||% default
}
