#' Set up a local model for natural-language PubMed searches
#'
#' Install and open Ollama for macOS or Windows, then run this function once.
#' The function downloads the model into Ollama's local model storage if needed.
#' If the download fails, see the \href{https://github.com/reedliu/genekitr/blob/master/docs/QUICK_START.md#if-the-model-download-fails}{manual download guide}.
#' @param model A local Ollama model name. Defaults to `qwen2.5:1.5b`.
#' @param progress Show download progress. Defaults to TRUE in interactive R sessions.
#' @return Invisibly, TRUE when the model is ready and FALSE when Ollama
#'   needs to be installed or started.
#' @seealso \code{getPubmed}
#' @export
setupPubmedModel <- function(model = pubmedModel(), progress = interactive()) {
  model <- pubmedModel(model)
  if (!is.logical(progress) || length(progress) != 1L || is.na(progress)) {
    stop("'progress' must be TRUE or FALSE.", call. = FALSE)
  }
  installed <- pubmedOllamaModels()
  if (is.null(installed)) {
    message("Install and open the Ollama app, then rerun setupPubmedModel().\n",
            "macOS or Windows installer: https://ollama.com/download")
    return(invisible(FALSE))
  }

  if (!pubmedLocalModelReady(model, installed)) {
    message("Downloading ", model, " with Ollama. The first download may take several minutes.")
    pubmedPullModel(model, progress)
    if (!pubmedLocalModelReady(model)) {
      stop("Ollama did not report a local copy of the downloaded model.", call. = FALSE)
    }
  }

  options(genekitr.pubmed_model = model)
  message("Local PubMed model is ready. Run getPubmed(question = ...).")
  invisible(TRUE)
}

pubmedPullModel <- function(model, progress) {
  buffer <- raw()
  totals <- completed <- numeric()
  bar <- NULL
  verifying <- success <- failed <- FALSE
  proxy_redirect <- FALSE
  on.exit(if (!is.null(bar)) close(bar))

  show_complete <- function() {
    if (!is.null(bar)) {
      utils::setTxtProgressBar(bar, 100)
      close(bar)
      bar <<- NULL
    }
  }
  update <- function(line) {
    if (!length(line)) return()
    event <- tryCatch(jsonlite::fromJSON(rawToChar(line), simplifyVector = FALSE),
                      error = function(e) NULL)
    if (!is.list(event) || !is.null(event$error)) {
      failed <<- TRUE
      if (is.list(event) && is.character(event$error)) {
        proxy_redirect <<- proxy_redirect || any(grepl(
          "redirect target not allowed.*resolves to non-public", event$error, ignore.case = TRUE
        ))
      }
      return()
    }
    if (identical(event$status, "success")) success <<- TRUE
    if (!progress || verifying) return()
    if (isTRUE(event$status %in% c("verifying sha256 digest", "writing manifest"))) {
      show_complete()
      message("Verifying and saving the model.")
      verifying <<- TRUE
      return()
    }

    digest <- event$digest
    total <- event$total
    done <- event$completed
    if (!is.character(digest) || length(digest) != 1L ||
        !is.numeric(total) || !is.numeric(done) ||
        !isTRUE(is.finite(total) & total > 0 & is.finite(done))) return()
    totals[digest] <<- total
    completed[digest] <<- max(0, min(done, total))
    if (is.null(bar)) bar <<- utils::txtProgressBar(max = 100, style = 3, width = 30)
    utils::setTxtProgressBar(bar, min(99, 100 * sum(completed) / sum(totals)))
    utils::flush.console()
  }
  receive <- function(chunk) {
    buffer <<- c(buffer, chunk)
    line_end <- which(buffer == as.raw(10))
    line_start <- 1L
    for (end in line_end) {
      if (end > line_start) update(buffer[seq.int(line_start, end - 1L)])
      line_start <- end + 1L
    }
    if (line_start > 1L) buffer <<- buffer[-seq_len(line_start - 1L)]
  }

  response <- tryCatch(pubmedOllamaRequest("/api/pull", list(model = model, stream = TRUE),
                                          timeout = 3600, on_data = receive),
                       curl_error = function(e) NULL)
  update(buffer)
  download_help <- paste0("\nManual download (international and mainland China)\n",
                          "https://github.com/reedliu/genekitr/blob/master/docs/QUICK_START.md",
                          "#if-the-model-download-fails")
  if (proxy_redirect) {
    stop("Ollama blocked the model download because the registry's file host resolved to a non-public IP.",
         download_help, call. = FALSE)
  }
  if (is.null(response) || response$status_code != 200L || failed || !success) {
    stop("Ollama could not download ", model, ". Check your connection and free disk space.",
         download_help, call. = FALSE)
  }
  show_complete()
}

pubmedModel <- function(model = getOption("genekitr.pubmed_model", "qwen2.5:1.5b")) {
  if (!is.character(model) || length(model) != 1L || is.na(model) ||
      !grepl("^[A-Za-z0-9][A-Za-z0-9_.:-]*$", model) ||
      grepl("(?:^|[-:])cloud(?:[-:]|$)", model, ignore.case = TRUE, perl = TRUE)) {
    stop("Choose a local Ollama model, such as 'qwen2.5:1.5b'.", call. = FALSE)
  }
  model
}

pubmedOllamaModels <- function() {
  reply <- tryCatch(pubmedOllamaRequest("/api/tags"), curl_error_couldnt_connect = function(e) NULL)
  if (is.null(reply)) return(NULL)
  if (reply$status_code != 200L) {
    stop("Unable to list local Ollama models (HTTP ", reply$status_code, ").", call. = FALSE)
  }
  jsonlite::fromJSON(rawToChar(reply$content), simplifyVector = FALSE)$models
}

pubmedLocalModelReady <- function(model, installed = pubmedOllamaModels()) {
  tag <- if (grepl(":", model, fixed = TRUE)) model else paste0(model, ":latest")
  any(vapply(installed, function(entry) {
    identical(entry$name, tag) && !length(entry$remote_model) && !length(entry$remote_host)
  }, logical(1L)))
}

pubmedOllamaRequest <- function(path, payload = NULL, timeout = 5, on_data = NULL) {
  handle <- curl::new_handle(connecttimeout = 3, timeout = timeout,
                             noproxy = "127.0.0.1", followlocation = FALSE)
  if (!is.null(payload)) {
    curl::handle_setopt(handle, postfields = jsonlite::toJSON(payload, auto_unbox = TRUE))
    curl::handle_setheaders(handle, "Content-Type" = "application/json")
  }
  url <- paste0("http://127.0.0.1:11434", path)
  if (!is.null(on_data)) return(curl::curl_fetch_stream(url, on_data, handle = handle))
  curl::curl_fetch_memory(url, handle = handle)
}
