#' Import 'Panther' web result
#'
#' @param panther_file PANTHER overrepresentation report file.
#' @return A data frame with the reported statistics and plot columns.
#' @export
importPanther <- function(panther_file) {
  ext <- tolower(tools::file_ext(panther_file))
  if (ext %in% c("txt", "tsv", "csv")) {
    lines <- readLines(panther_file, warn = FALSE)
    header <- which(grepl("REFLIST", lines, ignore.case = TRUE) &
                      grepl("fold[[:space:]]*enrichment", lines, ignore.case = TRUE))
    if (length(header) != 1L) {
      stop("Could not locate the PANTHER overrepresentation report header.", call. = FALSE)
    }
    separator <- if (ext == "csv") "," else "\t"
    dat <- utils::read.table(text = lines[seq.int(header, length(lines))], header = TRUE,
                             sep = separator, check.names = FALSE, comment.char = "",
                             quote = if (ext == "csv") "\"" else "")
  } else {
    if (!requireNamespace("rio", quietly = TRUE)) {
      stop("Install rio to import a PANTHER spreadsheet.", call. = FALSE)
    }
    dat <- rio::import(panther_file, col_names = FALSE)
    header <- which(apply(dat, 1L, function(row) {
      any(grepl("REFLIST", row, ignore.case = TRUE)) &&
        any(grepl("fold[[:space:]]*enrichment", row, ignore.case = TRUE))
    }))
    if (length(header) != 1L) stop("Could not locate the PANTHER report header.", call. = FALSE)
    names(dat) <- as.character(unlist(dat[header, ], use.names = FALSE))
    dat <- dat[seq_len(nrow(dat)) > header, , drop = FALSE]
  }
  headers <- names(dat)
  size_headers <- which(grepl("\\([0-9,]+\\)[[:space:]]*$", headers))
  reference <- intersect(size_headers, which(grepl("REFLIST", headers, ignore.case = TRUE)))
  input <- setdiff(size_headers, c(1L, reference))
  if (length(reference) != 1L || length(input) != 1L) {
    stop("PANTHER report needs one analyzed-list size and one reference-list size.",
         call. = FALSE)
  }
  list_size <- function(index) {
    size <- sub("^.*\\(([0-9,]+)\\)[[:space:]]*$", "\\1", headers[index])
    as.numeric(gsub(",", "", size, fixed = TRUE))
  }
  read_number <- function(pattern) {
    column <- which(grepl(pattern, headers, ignore.case = TRUE))
    if (length(column) != 1L) return(rep(NA_real_, nrow(dat)))
    suppressWarnings(as.numeric(as.character(dat[[column]])))
  }
  term <- trimws(as.character(dat[[1L]]))
  has_id <- grepl("\\([[:alnum:]_.:-]+:[[:alnum:]_.:-]+\\)$", term) |
    grepl("\\((PTHR|R-[[:upper:]]{3}-)[[:alnum:]_.:-]+\\)$", term)
  dat$ID <- ifelse(has_id, sub("^.*\\(([^()]*)\\)$", "\\1", term), term)
  dat$Description <- ifelse(has_id, trimws(sub("[[:space:]]*\\([^()]*\\)$", "", term)), term)
  dat$Count <- as.numeric(dat[[input]])
  term_size <- as.numeric(dat[[reference]])
  dat$GeneRatio <- dat$Count / list_size(input)
  dat$BgRatio <- term_size / list_size(reference)
  dat$RichFactor <- ifelse(term_size > 0, dat$Count / term_size, NA_real_)
  reported_fold <- read_number("fold[[:space:]]*enrichment")
  calculated_fold <- ifelse(dat$BgRatio > 0, dat$GeneRatio / dat$BgRatio, NA_real_)
  dat$FoldEnrich <- ifelse(is.finite(reported_fold), reported_fold, calculated_fold)
  dat$pvalue <- read_number("raw[[:space:]]*p[ -]*value|^p[ -]*value$")
  dat$qvalue <- read_number("FDR")
  dat[c("ID", "Description", setdiff(names(dat), c("ID", "Description")))]
}
