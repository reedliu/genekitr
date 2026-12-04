#' Find binding evidence near a gene's transcription start site
#'
#' Look up ChIP-Atlas peaks for one regulator and one or more target genes.
#'
#' @param regulator One official gene symbol as listed in ChIP-Atlas.
#' @param target One or more target gene symbols. Matching ignores case.
#' @param cell Optional ChIP-Atlas biosample labels. Matching ignores case,
#'   spaces, hyphens and underscores. Omit to use all available experiments.
#' @param species Use \code{"human"} (hg38) or \code{"mouse"} (mm10).
#' @param output Use \code{"simple"} for counts or \code{"full"} for
#'   individual experiments, scores and links.
#' @param window Distance in kb on each side of the transcription start site.
#'   ChIP-Atlas provides windows of 1 (default), 5 and 10 kb.
#' @param projects Set to \code{TRUE} to look up BioProject identifiers from ENA.
#' @return A data frame. The simple table gives the number of selected
#'   experiments and the number with a reported peak for each target and
#'   requested biosample. The \code{status} column distinguishes
#'   \code{peak_reported}, \code{no_peak_reported}, \code{no_experiments},
#'   and \code{target_not_listed}. Full output includes zero scores for
#'   available experiments without a reported peak. Missing targets and
#'   biosamples have no rows in full output. The \code{provenance} attribute
#'   records the assembly, window, source URL, download date and checksum.
#'   With \code{projects = TRUE}, the simple table counts distinct BioProjects
#'   and lists how many experiments lack a project mapping.
#'   Full output adds a BioProject identifier per experiment.
#' @details For each experiment, ChIP-Atlas reports the highest MACS2 peak
#'   score within the selected window around the target's transcription start site.
#'   Several experiment IDs can belong to the same BioProject. A missing
#'   mapping or a temporary ENA outage gives \code{NA} in the experiment
#'   detail. Summary project counts cover mapped experiments and are
#'   \code{NA} when experiments exist and none can be mapped.
#'   For an unavailable biosample, the message shows available labels and counts.
#'   Use the biosample
#'   labels and source links to check the context. Use \code{genReg()} to
#'   check how expression responds after perturbation.
#' @seealso \code{\link{genReg}()}\cr
#'   \href{https://reedliu.github.io/genekitr/genbind.html}{Online function guide}
#' @examples
#' \donttest{
#' genBind("TP53", "CDKN1A", cell = "HCT 116")
#' genBind("Yy1", c("Id4", "Tcf4"), cell = c("C2C12", "Skeletal muscle"),
#'         species = "mouse")
#' genBind("Yy1", c("Tcf4", "Tcf7l2"), cell = "C2C12",
#'         species = "mouse", output = "full", window = 5)
#' }
#' @export
genBind <- function(regulator, target, cell = NULL, species = c("human", "mouse"),
                    output = c("simple", "full"), window = 1, projects = FALSE) {
  species <- match.arg(species)
  output <- match.arg(output)
  if (!is.logical(projects) || length(projects) != 1L || is.na(projects) || !is.null(dim(projects))) {
    stop("Choose TRUE or FALSE for 'projects'.", call. = FALSE)
  }
  if (!is.numeric(window) || is.complex(window) || length(window) != 1L || !is.null(dim(window)) ||
      !window %in% c(1, 5, 10)) {
    stop("Choose 'window' in kb from 1, 5 or 10.", call. = FALSE)
  }
  regulator <- bindSymbols(regulator, "regulator")
  if (length(regulator) != 1L) stop("Supply one regulator symbol.", call. = FALSE)
  if (species == "human") regulator <- toupper(regulator)
  target <- bindSymbols(target, "target")
  target <- target[!duplicated(toupper(target))]
  if (!is.null(cell) && (!is.character(cell) || !is.null(dim(cell)) || !length(cell) ||
                        anyNA(cell) || any(!nzchar(trimws(cell))))) {
    stop("Supply ChIP-Atlas biosample labels in 'cell'.", call. = FALSE)
  }

  assembly <- if (species == "human") "hg38" else "mm10"
  atlas <- bindAtlas(assembly, regulator, as.integer(window))
  header <- strsplit(atlas$lines[[1L]], "\t", fixed = TRUE)[[1L]]
  experiment_columns <- grep("^[SED]RX[0-9]+\\|.+$", header)
  experiments <- sub("\\|.*$", "", header[experiment_columns])
  biosamples <- sub("^[^|]+\\|", "", header[experiment_columns])
  if (!identical(header[1:2], c("Target_genes", paste0(regulator, "|Average"))) ||
      !length(experiments) || anyDuplicated(experiments)) {
    stop("ChIP-Atlas returned an unexpected target-gene table.", call. = FALSE)
  }
  cell_key <- function(x) gsub("[[:space:]_-]+", "", toupper(x))
  biosample_keys <- cell_key(biosamples)
  groups <- if (is.null(cell)) {
    list(All = seq_along(experiments))
  } else {
    cell <- trimws(cell)
    cell <- cell[!duplicated(cell_key(cell))]
    stats::setNames(lapply(cell_key(cell), function(key) which(biosample_keys == key)), cell)
  }
  missing_cells <- names(groups)[lengths(groups) == 0L]
  if (length(missing_cells)) bindSuggestCells(missing_cells, biosamples)

  data <- atlas$lines[-1L]
  symbols <- sub("\t.*$", "", data)
  selected <- toupper(symbols) %in% toupper(target)
  if (anyDuplicated(toupper(symbols[selected]))) {
    stop("ChIP-Atlas returned duplicate rows for a target gene.", call. = FALSE)
  }
  targets <- match(toupper(target), toupper(symbols))
  project_ids <- rep(NA_character_, length(experiments))
  if (projects && any(!is.na(targets))) {
    selected <- sort(unique(unlist(groups, use.names = FALSE)))
    project_ids[selected] <- bindProjects(experiments[selected])
  }
  rows <- lapply(seq_along(target), function(i) {
    row <- targets[[i]]
    if (is.na(row)) {
      label <- target[[i]]
      scores <- rep(NA_real_, length(experiments))
    } else {
      columns <- strsplit(data[[row]], "\t", fixed = TRUE)[[1L]]
      label <- symbols[[row]]
      scores <- suppressWarnings(as.numeric(columns[experiment_columns]))
      if (any(!is.finite(scores) | scores < 0)) {
        stop("ChIP-Atlas returned an invalid peak score for ", label, ".", call. = FALSE)
      }
    }
    if (output == "full") {
      take <- if (is.na(row)) integer() else sort(unique(unlist(groups, use.names = FALSE)))
      links <- if (length(take)) paste0("https://chip-atlas.org/view?id=", experiments[take]) else character()
      detail <- data.frame(regulator = rep(regulator, length(take)), target = rep(label, length(take)),
                           cell = biosamples[take], accession = experiments[take],
                           score = scores[take], source_url = links)
      if (projects) detail$bioproject <- project_ids[take]
      return(detail)
    }
    total <- lengths(groups)
    with_peak <- vapply(groups, function(index) sum(scores[index] > 0), integer(1L))
    status <- ifelse(total == 0L, "no_experiments",
                     ifelse(with_peak > 0L, "peak_reported", "no_peak_reported"))
    if (is.na(row)) {
      total[] <- NA_integer_
      with_peak[] <- NA_integer_
      status[] <- "target_not_listed"
    }
    summary <- data.frame(regulator = regulator, target = label, cell = names(groups),
                          experiments = unname(total), with_peak = unname(with_peak), status = unname(status))
    if (projects) {
      summary$unmapped_experiments <- vapply(groups, function(index) sum(is.na(project_ids[index])), integer(1L))
      count_projects <- function(index, peak_only = FALSE) {
        if (is.na(row) || (length(index) && all(is.na(project_ids[index])))) return(NA_integer_)
        if (peak_only) index <- index[scores[index] > 0]
        length(unique(stats::na.omit(project_ids[index])))
      }
      summary$projects <- vapply(groups, count_projects, integer(1L))
      summary$projects_with_peak <- vapply(groups, count_projects, integer(1L), peak_only = TRUE)
      if (is.na(row)) summary$unmapped_experiments[] <- NA_integer_
    }
    summary
  })
  result <- dplyr::bind_rows(rows)
  attr(result, "provenance") <- atlas$provenance
  if (projects) attr(result, "provenance")$project_source <- "European Nucleotide Archive (ENA)"
  result
}

bindSuggestCells <- function(missing, biosamples) {
  counts <- sort(table(biosamples), decreasing = TRUE)
  labels <- names(counts)
  keys <- gsub("[[:space:]_-]+", "", tolower(labels))
  suggestions <- vapply(missing, function(cell) {
    words <- strsplit(tolower(cell), "[^a-z0-9]+")[[1L]]
    words <- words[nchar(words) >= 3L & !words %in% c("cell", "cells", "tissue", "tissues")]
    related <- vapply(words, function(word) grepl(word, keys, fixed = TRUE),
                      logical(length(labels)))
    candidates <- labels[rowSums(matrix(related, nrow = length(labels))) > 0L]
    if (!length(candidates)) candidates <- labels
    examples <- utils::head(candidates, 3L)
    paste0(cell, " (try ", paste0(examples, " [", counts[examples], "]", collapse = ", "), ")")
  }, character(1L))
  message("No ChIP-Atlas experiments for ", paste(suggestions, collapse = "; "),
          ". Brackets show experiment counts.")
}

bindProjects <- local({
  cache <- new.env(parent = emptyenv())
  function(experiments) {
    missing <- experiments[!vapply(experiments, exists, logical(1L), envir = cache, inherits = FALSE)]
    batches <- split(missing, ceiling(seq_along(missing) / 50L))
    unavailable <- FALSE
    for (batch in batches) {
      matches <- tryCatch(fetchBindProjects(batch), error = function(error) NULL)
      if (is.null(matches)) {
        unavailable <- TRUE
        next
      }
      for (experiment in batch) {
        ids <- unique(matches$study_accession[matches$experiment_accession == experiment])
        assign(experiment, if (length(ids) == 1L) ids else NA_character_, envir = cache)
      }
    }
    if (unavailable) message("ENA BioProject lookup was incomplete. Peak results are available.")
    vapply(experiments, get0, character(1L), envir = cache, inherits = FALSE, ifnotfound = NA_character_)
  }
})

fetchBindProjects <- function(experiments) {
  query <- paste(sprintf('experiment_accession="%s"', experiments), collapse = " OR ")
  body <- paste0("result=read_run&fields=experiment_accession,study_accession&limit=0&query=",
                 curl::curl_escape(query))
  handle <- curl::new_handle(postfields = body, connecttimeout = 5, timeout = 15)
  for (attempt in seq_len(2L)) {
    response <- tryCatch(curl::curl_fetch_memory("https://www.ebi.ac.uk/ena/portal/api/search", handle),
                         error = identity)
    if (!inherits(response, "error") && !response$status_code %in% c(408L, 429L, 500L, 502L, 503L, 504L)) break
  }
  if (inherits(response, "error")) stop(response)
  if (response$status_code != 200L || !length(response$content)) stop("ENA request failed.")
  matches <- utils::read.delim(text = rawToChar(response$content), colClasses = "character")
  columns <- c("experiment_accession", "study_accession")
  if (!all(columns %in% names(matches))) stop("ENA returned unexpected BioProject columns.")
  matches <- matches[matches$experiment_accession %in% experiments &
                     grepl("^PRJ[EDN][A-Z][0-9]+$", matches$study_accession), columns, drop = FALSE]
  unique(matches)
}

bindSymbols <- function(value, argument) {
  if (!is.character(value) || !is.null(dim(value)) || !length(value) ||
      anyNA(value) || any(!grepl("^[A-Za-z0-9][A-Za-z0-9._-]*$", trimws(value)))) {
    stop("Supply gene symbols in '", argument, "'.", call. = FALSE)
  }
  trimws(value)
}

bindAtlas <- local({
  cache <- list()
  function(assembly, regulator, window) {
    key <- paste(assembly, regulator, window)
    atlas <- cache[[key]]
    if (is.null(atlas)) {
      url <- paste0("https://chip-atlas.dbcls.jp/data/", assembly, "/target/", regulator, ".", window, ".tsv")
      file <- tempfile(fileext = ".tsv")
      on.exit(unlink(file))
      if (interactive()) message("Downloading ChIP-Atlas binding data for ", regulator, " (\u00b1", window, " kb).")
      handle <- curl::new_handle(connecttimeout = 10, timeout = 90, accept_encoding = "")
      for (attempt in seq_len(2L)) {
        response <- tryCatch(curl::curl_fetch_disk(url, file, handle), error = identity)
        if (!inherits(response, "error") && !response$status_code %in% c(408L, 500L, 502L, 503L, 504L)) break
        unlink(file)
      }
      if (inherits(response, "error")) {
        stop("Could not download ChIP-Atlas binding data: ", conditionMessage(response), call. = FALSE)
      }
      if (response$status_code == 404L) {
        stop("ChIP-Atlas has no target-gene table for ", regulator, " (", assembly,
             ", \u00b1", window, " kb). Check the official regulator symbol and window.", call. = FALSE)
      }
      if (response$status_code != 200L) {
        stop("ChIP-Atlas returned HTTP ", response$status_code, ".", call. = FALSE)
      }
      lines <- readLines(file, warn = FALSE, encoding = "UTF-8")
      if (length(lines) < 2L || !startsWith(lines[[1L]], "Target_genes\t")) {
        stop("ChIP-Atlas returned an unexpected target-gene table.", call. = FALSE)
      }
      atlas <- list(lines = lines, provenance = list(source = "ChIP-Atlas", assembly = assembly,
        tss_kb = window, source_url = url, retrieved_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
        sha256 = digest::digest(file, algo = "sha256", file = TRUE)))
    }
    cache <<- utils::tail(c(cache[setdiff(names(cache), key)],
                             stats::setNames(list(atlas), key)), 6L)
    atlas
  }
})
