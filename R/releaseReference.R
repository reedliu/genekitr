releaseReference <- function(resource) {
  references <- list(
    "paired-geo.rds" = c("paired-geo.rds",
      "e102e6bee7171ac60864e4f2088e1027a195004a47351968fb38701d979366f7"),
    "regulation-preview.rds" = c("regulation/reference.rds",
      "bf7acc3e2361a7eb5244d6ef3c2e0d017246438563abdbdab1ee32285c241a47")
  )
  spec <- references[[resource]]
  commit <- "38863f9e6483f867dfca642ec43365bd960728d6"
  asset <- paste0("inst/extdata/", spec[1L])
  directory <- file.path(tools::R_user_dir("genekitr", "cache"), "references")
  path <- file.path(directory, resource)
  valid <- function(file) {
    file.exists(file) && isTRUE(tryCatch(
      identical(digest::digest(file, algo = "sha256", file = TRUE), spec[2L]),
      error = function(e) FALSE
    ))
  }
  if (valid(path)) return(path)
  if (!dir.exists(directory)) dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(directory) || file.access(directory, 2L) != 0L) {
    stop("Cannot write the Genekitr reference cache: ", directory, call. = FALSE)
  }

  message("Downloading the Genekitr reference ", resource, " for first use.")
  staging <- tempfile(tmpdir = directory)
  on.exit(unlink(staging))
  urls <- c(
    paste0("https://raw.githubusercontent.com/reedliu/genekitr/", commit, "/", asset),
    paste0("https://api.github.com/repos/reedliu/genekitr/contents/", asset, "?ref=", commit),
    paste0("https://cdn.jsdelivr.net/gh/reedliu/genekitr@", commit, "/", asset)
  )
  if (verifiedReferenceDownload(urls, staging, valid, timeout = 60L)) {
    if (valid(path) || file.rename(staging, path) || valid(path)) return(path)
    stop("Cannot save the Genekitr reference in ", directory, ".", call. = FALSE)
  }
  stop("Could not download and verify ", resource,
       ". Check your internet connection and retry the query.", call. = FALSE)
}
