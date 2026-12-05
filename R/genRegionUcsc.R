regionUcscBatch <- function(genome, windows) {
  groups <- regionUcscGroups(windows)
  queries <- do.call(rbind, lapply(groups, function(indices) {
    query <- windows[indices[1L], , drop = FALSE]
    query$left <- min(windows$left[indices])
    query$right <- max(windows$right[indices])
    query
  }))
  tracks <- regionUcscRead(genome, queries)
  result <- vector("list", nrow(windows))
  retry <- integer()
  for (i in seq_along(groups)) {
    indices <- groups[[i]]
    data <- tracks[[i]]
    if (is.null(data)) {
      if (length(indices) == 1L) regionUcscIncomplete(windows[indices, ])
      retry <- c(retry, indices)
    } else if (length(indices) == 1L || !nrow(data)) {
      result[indices] <- rep(list(data), length(indices))
    } else {
      gene <- queries$track[i] == "ncbiRefSeq"
      left <- if (gene) data$txStart else data$chromStart
      right <- if (gene) data$txEnd else data$chromEnd
      result[indices] <- lapply(indices, function(j) {
        data[left < windows$right[j] & right >= windows$left[j], , drop = FALSE]
      })
    }
  }
  if (length(retry)) {
    recovered <- regionUcscRead(genome, windows[retry, , drop = FALSE])
    incomplete <- which(vapply(recovered, is.null, logical(1L)))
    if (length(incomplete)) regionUcscIncomplete(windows[retry[incomplete[1L]], ])
    result[retry] <- recovered
  }
  result
}

regionUcscGroups <- function(windows) {
  order_by_region <- order(windows$track, windows$chr, windows$left, windows$right)
  track_chr <- paste(windows$track, windows$chr)
  membership <- integer(nrow(windows))
  group <- 0L
  # Limit merged spans so a dense track can still fit in the UCSC response.
  for (i in order_by_region) {
    if (!group || track_chr[i] != previous || windows$left[i] > right ||
        max(right, windows$right[i]) - left + 1 > 500000L) {
      group <- group + 1L
      left <- windows$left[i]
      right <- windows$right[i]
      previous <- track_chr[i]
    }
    membership[i] <- group
    right <- max(right, windows$right[i])
  }
  split(order_by_region, membership[order_by_region])
}

regionUcscRead <- function(genome, queries) {
  urls <- paste0("https://api.genome.ucsc.edu/getData/track?genome=", genome,
    ";track=", queries$track, ";chrom=", queries$chr, ";start=", sprintf("%.0f", queries$left - 1),
    ";end=", sprintf("%.0f", queries$right), ";maxItemsOutput=10000")
  responses <- regionUcscFetch(urls)
  lapply(seq_along(urls), function(i) {
    response <- responses[[i]]
    track <- queries$track[i]
    if (!identical(response$genome, genome) || !identical(response$track, track) ||
        !identical(response$chrom, queries$chr[i]) || is.null(response[[track]])) {
      stop("UCSC did not return the requested ", track, " track for ", queries$chr[i], ".", call. = FALSE)
    }
    data <- as.data.frame(response[[track]])
    count <- response$itemsReturned
    if (!nrow(data) && is.null(count)) return(data)
    if (length(count) != 1L || is.na(count) || nrow(data) != count || count >= 10000L) return(NULL)
    data
  })
}

regionUcscIncomplete <- function(query) {
  stop("UCSC did not return a complete ", query$track, " track for ", query$chr,
       ". Use a shorter interval.", call. = FALSE)
}

regionUcscFetch <- function(urls) {
  pool <- curl::new_pool(total_con = 3L, host_con = 3L, multiplex = FALSE)
  on.exit(invisible(lapply(curl::multi_list(pool), curl::multi_cancel)))
  replies <- vector("list", length(urls))
  send <- function(i) {
    curl::curl_fetch_multi(urls[[i]],
      done = function(response) replies[[i]] <<- response,
      fail = function(message) replies[[i]] <<- list(error = message),
      pool = pool, handle = curl::new_handle(connecttimeout = 5, timeout = 20))
  }
  indices <- seq_along(urls)
  for (wave in split(indices, ceiling(indices / 12L))) {
    pending <- wave
    for (attempt in seq_len(2L)) {
      invisible(lapply(pending, send))
      curl::multi_run(pool = pool)
      status <- vapply(replies[pending], function(reply) {
        if (is.null(reply$status_code)) NA_integer_ else as.integer(reply$status_code)
      }, integer(1L))
      if (any(status == 429L, na.rm = TRUE)) {
        stop("UCSC is rate-limiting region queries. Try the batch again later.", call. = FALSE)
      }
      retry <- is.na(status) | status %in% c(408L, 500L, 502L, 503L, 504L)
      for (i in which(!retry)) replies[[pending[i]]] <- list(data = contextJsonResponse(replies[[pending[i]]]))
      if (!any(retry)) break
      if (attempt == 2L) {
        i <- which(retry)[1L]
        issue <- if (is.na(status[i])) replies[[pending[i]]]$error else paste("HTTP", status[i])
        stop("Could not retrieve the UCSC region tracks (", issue, ").", call. = FALSE)
      }
      pending <- pending[retry]
      Sys.sleep(0.5)
    }
  }
  lapply(replies, `[[`, "data")
}
