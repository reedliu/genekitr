# A date belongs to a reference only when the sidecar checksum matches its bytes.
annotationReferenceVersion <- function(path, checksum) {
  fallback <- list(date = NA_character_, version = substr(checksum, 1L, 12L))
  sidecar <- paste0(path, ".version.tsv")
  if (!file.exists(sidecar)) return(fallback)
  metadata <- tryCatch(utils::read.delim(sidecar, colClasses = "character",
                                         comment.char = "", quote = ""),
                       error = function(e) NULL)
  if (is.null(metadata) || !identical(names(metadata), c("date", "version", "md5")) ||
      nrow(metadata) != 1L || anyNA(metadata) || !identical(metadata$md5, checksum) ||
      !grepl("^\\d{4}-\\d{2}-\\d{2}$", metadata$date) ||
      !grepl("^[0-9a-f]{12}$", metadata$version)) {
    return(fallback)
  }
  list(date = metadata$date, version = metadata$version)
}

reportAnnotationVersion <- function(source, version) {
  date <- if (is.na(version$date)) "date unavailable" else paste("dated", version$date)
  message("Genekitr is using ", source, ", ", date, ", version ", version$version, ".")
}

legacyAnnotationVersion <- function(path, response) {
  checksum <- unname(tools::md5sum(path))
  known_dates <- c(c9c0b4f1da68ff629b3631a73075520d = "2024-10-16",
                   "1b01dfad1263f0b69aedac3df38d715d" = "2024-10-16",
                   ff279018838f2b8144f71da1c6c3c384 = "2023-04-14")
  date <- unname(known_dates[checksum])
  remote <- attr(response, "annotation_metadata")
  if (!is.null(remote) && identical(checksum, remote$etag)) {
    # HTTP month names are English even when the R locale is different.
    fields <- strsplit(remote$last_modified, " +")[[1L]]
    if (length(fields) == 6L) {
      month <- match(fields[3L], month.abb)
      if (!is.na(month)) date <- sprintf("%s-%02d-%s", fields[4L], month, fields[2L])
    }
  }
  list(date = date, version = substr(checksum, 1L, 12L))
}
