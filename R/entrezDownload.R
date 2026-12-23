# Published references carry a date and a content-based version.
readPublishedEntrez <- function(path) {
  index <- jsonlite::read_json(path)
  fields <- c("date", "version", "sha256")
  patterns <- c("^\\d{4}-\\d{2}-\\d{2}$", "^[0-9a-f]{12}$", "^[0-9a-f]{64}$")
  if ("gene_info_sha256" %in% names(index)) {
    fields <- c(fields, "gene_info_sha256")
    patterns <- c(patterns, patterns[3L])
  }
  valid <- vapply(seq_along(fields), function(i) {
    value <- index[[fields[i]]]
    is.character(value) && length(value) == 1L && !is.na(value) &&
      grepl(patterns[i], value)
  }, logical(1))
  if (!all(valid) || index$version != substr(index$sha256, 1L, 12L)) {
    stop("Invalid published Entrez reference index.", call. = FALSE)
  }
  index
}

checkPublishedEntrez <- function(directory, expected = NULL, require_info = FALSE) {
  ref <- file.path(directory, "entrez-reference.tsv.gz")
  index <- readPublishedEntrez(file.path(directory, "latest.json"))
  fields <- c("date", "version", "sha256", "gene_info_sha256")
  if (!is.null(expected) && !identical(index[fields], expected[fields])) {
    stop("Cached Entrez reference does not match the published index.", call. = FALSE)
  }
  if (!file.exists(ref) || digest::digest(file = ref, algo = "sha256") != index$sha256) {
    stop("Published Entrez reference checksum failed.", call. = FALSE)
  }
  version <- annotationReferenceVersion(ref, unname(tools::md5sum(ref)))
  if (!identical(version, list(date = index$date, version = index$version))) {
    stop("Published Entrez reference version record does not match.", call. = FALSE)
  }
  if (require_info && is.null(index$gene_info_sha256)) {
    stop("The published reference lacks gene information.", call. = FALSE)
  }
  if (require_info) {
    info <- file.path(directory, "gene-info.tsv.gz")
    if (!file.exists(info) || digest::digest(file = info, algo = "sha256") != index$gene_info_sha256) {
      stop("Published gene information checksum failed.", call. = FALSE)
    }
  }
  ref
}

# Include replacement directories while preserving older paths used by other sessions.
entrezCacheDirectories <- function(cache) {
  directories <- list.dirs(cache, full.names = TRUE, recursive = FALSE)
  directories <- directories[grepl(
    "^\\d{4}-\\d{2}-\\d{2}-[0-9a-f]{12}(-[0-9a-f]+){0,2}$", basename(directories)
  )]
  directories[order(substr(basename(directories), 1L, 10L), file.mtime(directories),
                    decreasing = TRUE)]
}

findCachedEntrez <- function(directories, expected = NULL, require_info = FALSE) {
  for (directory in directories) {
    ref <- tryCatch(checkPublishedEntrez(directory, expected, require_info), error = function(e) NULL)
    if (!is.null(ref)) return(ref)
  }
  NULL
}

downloadEntrezFile <- function(url, path) {
  timeout <- min(getOption("timeout", 60), 30)
  project <- length(projectOssRoutes(url)) > 1L
  attempts <- if (project) 1L else 2L
  connect <- if (project) 4L else 10L
  if (project && endsWith(url, "/latest.json")) timeout <- min(timeout, 5L)
  for (attempt in seq_len(attempts)) {
    handle <- curl::new_handle(timeout = timeout, connecttimeout = min(connect, timeout))
    response <- tryCatch(curl::curl_fetch_disk(url, path, handle), error = identity)
    failed <- inherits(response, "error")
    if (!failed && response$status_code == 200L) return(invisible(NULL))
    unlink(path)
    if (!failed && !response$status_code %in% c(408L, 500L, 502L, 503L, 504L)) break
    if (attempt < attempts) Sys.sleep(0.5)
  }
  detail <- if (failed) conditionMessage(response) else paste("HTTP", response$status_code)
  stop("Entrez reference download failed for ", basename(url), ": ", detail, call. = FALSE)
}

entrezFileState <- function(paths) {
  file.info(paths)[c("size", "mtime", "ctime")]
}

# Check for updates once per R session and reuse a verified local file offline.
publishedEntrezReference <- local({
  active <- NULL
  fileState <- function(ref) {
    entrezFileState(c(ref, paste0(ref, ".version.tsv"), file.path(dirname(ref), "latest.json"),
                      file.path(dirname(ref), "gene-info.tsv.gz")))
  }
  function(manifest_url, require_info = FALSE) {
    if (!is.character(manifest_url) || length(manifest_url) != 1L || is.na(manifest_url) ||
        !grepl("^https://[^?#[:space:]]+/latest\\.json$", manifest_url)) {
      stop("Set the annotation manifest option to a published HTTPS latest.json URL.",
           call. = FALSE)
    }
    entry <- active[[manifest_url]]
    if (!is.null(entry) && (!require_info || entry$has_info) &&
        identical(fileState(entry$ref), entry$state)) {
      return(entry$ref)
    }

    cache <- file.path(tools::R_user_dir("genekitr", "cache"), "entrez",
                       digest::digest(manifest_url, algo = "sha256", serialize = FALSE))
    dir.create(cache, recursive = TRUE, showWarnings = FALSE)
    load_release <- function(url) {
      staging <- tempfile(".download-", tmpdir = cache)
      dir.create(staging)
      on.exit(unlink(staging, recursive = TRUE), add = TRUE)

      downloadEntrezFile(url, file.path(staging, "latest.json"))
      index <- readPublishedEntrez(file.path(staging, "latest.json"))
      release <- paste(index$date, index$version, sep = "-")
      has_info <- !is.null(index$gene_info_sha256)
      if (require_info && !has_info) stop("The published reference lacks gene information.")
      if (has_info) release <- paste(release, substr(index$gene_info_sha256, 1L, 12L), sep = "-")
      directories <- entrezCacheDirectories(cache)
      release_names <- basename(directories)
      candidates <- directories[release_names == release |
                                startsWith(release_names, paste0(release, "-"))]
      cached <- findCachedEntrez(candidates, index, require_info)
      if (!is.null(cached)) {
        cached
      } else {
        message("Downloading the Genekitr annotation reference. This may take a moment.")
        prefix <- paste0(sub("latest\\.json$", "", url), "releases/", release, "/")
        # Complete an already verified mapping-only cache without re-downloading its mapping.
        if (require_info) {
          mappings <- candidates[!file.exists(file.path(candidates, "gene-info.tsv.gz"))]
          mapping <- findCachedEntrez(mappings, index)
          if (!is.null(mapping)) {
            temporary <- file.path(staging, "gene-info.tsv.gz")
            downloadEntrezFile(paste0(prefix, "gene-info.tsv.gz"), temporary)
            if (!identical(digest::digest(file = temporary, algo = "sha256"), index$gene_info_sha256)) {
              stop("Published gene information checksum failed.", call. = FALSE)
            }
            target <- file.path(dirname(mapping), "gene-info.tsv.gz")
            suppressWarnings(file.rename(temporary, target))
            return(checkPublishedEntrez(dirname(mapping), index, require_info = TRUE))
          }
        }
        files <- c("entrez-reference.tsv.gz", "entrez-reference.tsv.gz.version.tsv",
                   if (require_info) "gene-info.tsv.gz")
        for (filename in files) {
          downloadEntrezFile(paste0(prefix, filename), file.path(staging, filename))
        }
        checkPublishedEntrez(staging, index, require_info)
        directory <- file.path(cache, release)
        if (dir.exists(directory) || !suppressWarnings(file.rename(staging, directory))) {
          directory <- tempfile(paste0(release, "-"), tmpdir = cache)
          if (!suppressWarnings(file.rename(staging, directory))) {
            stop("Could not save the Entrez reference to the cache.", call. = FALSE)
          }
        }
        file.path(directory, "entrez-reference.tsv.gz")
      }
    }
    result <- tryCatch(tryProjectOssRoutes(manifest_url, load_release), error = identity)

    if (inherits(result, "error")) {
      cached <- findCachedEntrez(entrezCacheDirectories(cache), require_info = require_info)
      if (is.null(cached)) {
        stop("Could not load the published Entrez reference. ", conditionMessage(result),
             call. = FALSE)
      }
      message("Could not refresh the Entrez reference. Using a verified cached version.")
      result <- cached
    }
    result <- normalizePath(result, winslash = "/", mustWork = TRUE)
    active[[manifest_url]] <<- list(ref = result, state = fileState(result),
                                   has_info = require_info)
    result
  }
})
