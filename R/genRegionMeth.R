regionOpcUrl <- function(file) {
  paste0("https://shen-ijones.s3.us-west-1.amazonaws.com/NH_Final_Brower/", file)
}

regionOpcCache <- function() {
  directory <- file.path(tools::R_user_dir("genekitr", "cache"), "region", "opc-2026")
  dir.create(directory, showWarnings = FALSE, recursive = TRUE)
  directory
}

regionOpcCpg <- function(windows) {
  packages <- c("Rsamtools", "GenomicRanges", "IRanges")
  installed <- vapply(packages, requireNamespace, logical(1L), quietly = TRUE)
  if (any(!installed)) {
    stop("Install the CpG query dependencies with BiocManager::install(c(",
         paste(dQuote(packages[!installed], q = FALSE), collapse = ", "), ")).", call. = FALSE)
  }
  file <- "OPC_CG.report.10.cov.browser.bed.gz"
  directory <- regionOpcCache()
  index <- file.path(directory, paste0(file, ".tbi"))
  downloaded <- !file.exists(index)
  index_path <- index
  if (downloaded) {
    index_path <- tempfile(tmpdir = directory, fileext = ".tbi")
    on.exit(unlink(index_path), add = TRUE)
    curl::curl_download(regionOpcUrl(paste0(file, ".tbi")), index_path,
                        handle = curl::new_handle(connecttimeout = 8, timeout = 30))
  }
  track <- Rsamtools::TabixFile(regionOpcUrl(file), index = index_path)
  open(track)
  rows <- tryCatch({
    available <- which(windows$chr %in% Rsamtools::seqnamesTabix(track))
    values <- rep(list(character()), nrow(windows))
    if (length(available)) {
      selected <- windows[available, , drop = FALSE]
      ranges <- GenomicRanges::GRanges(selected$chr, IRanges::IRanges(selected$left, selected$right))
      values[available] <- Rsamtools::scanTabix(track, param = ranges)
    }
    values
  }, finally = close(track))
  result <- Map(regionOpcCpgRows, rows, windows$chr, windows$left, windows$right)
  if (downloaded && !file.rename(index_path, index) && !file.exists(index)) {
    stop("Could not save the OPC CpG index in the cache.", call. = FALSE)
  }
  result
}

regionOpcCpgRows <- function(lines, chr, left, right) {
  data <- if (length(lines)) {
    utils::read.delim(text = lines, header = FALSE, quote = "", comment.char = "",
                     col.names = c("chr", "start", "end", "context", "fraction", "strand", "coverage"),
                     colClasses = c("character", "integer", "integer", "character",
                                    "numeric", "character", "integer"))
  } else {
    data.frame(chr = character(), start = integer(), end = integer(), context = character(),
               fraction = numeric(), strand = character(), coverage = integer())
  }
  if (anyNA(data) || any(data$chr != chr | data$end != data$start + 1L | data$context != "CG" |
      !data$strand %in% c("+", "-") | !is.finite(data$fraction) | data$fraction < 0 | data$fraction > 1 |
      data$coverage < 1L)) {
    stop("The published OPC CpG track has unexpected values.", call. = FALSE)
  }
  data <- data[data$end >= left & data$end <= right, , drop = FALSE]
  rows <- regionRows("OPC CpG", paste0(data$chr, ":", data$end, ":", data$strand),
                     chr, data$end, data$end, "Human fetal OPC WGBS", strand = data$strand)
  rows$methylation <- data$fraction
  rows$coverage <- data$coverage
  rows
}
