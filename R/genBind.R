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
#' @return A data frame. The simple table gives the number of selected
#'   experiments and the number with a reported peak for each target and
#'   requested biosample. The \code{status} column distinguishes
#'   \code{peak_reported}, \code{no_peak_reported}, \code{no_experiments},
#'   and \code{target_not_listed}. Full output includes zero scores for
#'   available experiments without a reported peak. Missing targets and
#'   biosamples have no rows in full output. The \code{provenance} attribute
#'   records the assembly, window, source URL, download date and checksum.
#' @details For each experiment, ChIP-Atlas reports the highest MACS2 peak
#'   score within the selected window around the target's transcription start site.
#'   Several experiment IDs can come from the same study. Use the biosample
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
                    output = c("simple", "full"), window = 1) {
  species <- match.arg(species)
  output <- match.arg(output)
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
  groups <- if (is.null(cell)) {
    list(All = seq_along(experiments))
  } else {
    cell <- trimws(cell)
    cell <- cell[!duplicated(cell_key(cell))]
    stats::setNames(lapply(cell_key(cell), function(key) which(cell_key(biosamples) == key)), cell)
  }

  data <- atlas$lines[-1L]
  symbols <- sub("\t.*$", "", data)
  selected <- toupper(symbols) %in% toupper(target)
  if (anyDuplicated(toupper(symbols[selected]))) {
    stop("ChIP-Atlas returned duplicate rows for a target gene.", call. = FALSE)
  }
  targets <- match(toupper(target), toupper(symbols))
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
      return(data.frame(regulator = rep(regulator, length(take)), target = rep(label, length(take)),
                        cell = biosamples[take], accession = experiments[take],
                        score = scores[take], source_url = links))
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
    data.frame(regulator = regulator, target = label, cell = names(groups),
               experiments = unname(total), with_peak = unname(with_peak), status = unname(status))
  })
  result <- dplyr::bind_rows(rows)
  attr(result, "provenance") <- atlas$provenance
  result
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
      response <- tryCatch(curl::curl_fetch_disk(url, file, handle),
        error = function(error) {
          stop("Could not download ChIP-Atlas binding data: ", conditionMessage(error), call. = FALSE)
        })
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
                             stats::setNames(list(atlas), key)), 2L)
    atlas
  }
})
