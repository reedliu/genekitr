#' Set up a local model for natural-language PubMed searches
#'
#' Install and open Ollama for macOS or Windows, then run this function once.
#' The function downloads the model into Ollama's local model storage if needed.
#' @param model A local Ollama model name. Defaults to `qwen2.5:1.5b`.
#' @return Invisibly, TRUE when the model is ready and FALSE when Ollama
#'   needs to be installed or started.
#' @seealso \code{getPubmed}
#' @export
setupPubmedModel <- function(model = pubmedModel()) {
  model <- pubmedModel(model)
  installed <- pubmedOllamaModels()
  if (is.null(installed)) {
    message("Install and open the Ollama app, then rerun setupPubmedModel().\n",
            "macOS or Windows installer: https://ollama.com/download")
    return(invisible(FALSE))
  }

  if (!pubmedLocalModelReady(model, installed)) {
    message("Downloading ", model, " with Ollama. The first download may take several minutes.")
    response <- pubmedOllamaRequest("/api/pull", list(model = model, stream = FALSE), timeout = 3600)
    if (response$status_code != 200L ||
        !identical(jsonlite::fromJSON(rawToChar(response$content))$status, "success")) {
      stop("Ollama could not download ", model, ". Check your connection and free disk space.",
           call. = FALSE)
    }
    if (!pubmedLocalModelReady(model)) {
      stop("Ollama did not report a local copy of the downloaded model.", call. = FALSE)
    }
  }

  options(genekitr.pubmed_model = model)
  message("Local PubMed model is ready. Run getPubmed(question = ...).")
  invisible(TRUE)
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

pubmedOllamaRequest <- function(path, payload = NULL, timeout = 5) {
  handle <- curl::new_handle(connecttimeout = 3, timeout = timeout,
                             noproxy = "127.0.0.1", followlocation = FALSE)
  if (!is.null(payload)) {
    curl::handle_setopt(handle, postfields = jsonlite::toJSON(payload, auto_unbox = TRUE))
    curl::handle_setheaders(handle, "Content-Type" = "application/json")
  }
  curl::curl_fetch_memory(paste0("http://127.0.0.1:11434", path), handle = handle)
}
