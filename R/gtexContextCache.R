# Cache successful GTEx v8 snapshots for the unfiltered context lookup.
contextGtexCachePath <- function(gene_id) {
  if (!isTRUE(getOption("genekitr.gtex_cache", TRUE))) return(NULL)
  id <- sub("^(ENSG[0-9]+)\\.[0-9]+$", "\\1", gene_id)
  key <- digest::digest(id, algo = "sha256", serialize = FALSE)
  file.path(tools::R_user_dir("genekitr", "cache"), "context", "gtex-v8-v26",
            paste0(key, ".rds"))
}

readContextGtexCache <- function(path) {
  if (is.null(path)) return(NULL)
  modified <- file.mtime(path)
  age <- as.numeric(difftime(Sys.time(), modified, units = "hours"))
  if (is.na(age) || age < 0 || age >= 24) return(NULL)
  item <- tryCatch(suppressWarnings(readRDS(path)), error = function(e) NULL)
  if (!is.list(item) || !identical(item$source, "gtex") ||
      !identical(item$dataset, "GTEx v8") || !identical(item$unit, "TPM") ||
      !identical(item$url, "https://gtexportal.org/home/") ||
      !identical(item$status, "available") || length(item$retrieved) != 1L ||
      length(item$gene) != 1L || length(item$ensembl) != 1L ||
      !is.data.frame(item$data) || !nrow(item$data) ||
      !identical(names(item$data), c("tissue", "median_tpm", "ontology_id")) ||
      !is.numeric(item$data$median_tpm)) {
    return(NULL)
  }
  item
}

writeContextGtexCache <- function(path, item) {
  if (is.null(path)) return(invisible(NULL))
  directory <- dirname(path)
  tryCatch(suppressWarnings({
    if (!dir.exists(directory)) dir.create(directory, recursive = TRUE)
    if (!dir.exists(directory)) return(invisible(NULL))
    temporary <- tempfile(tmpdir = directory)
    on.exit(unlink(temporary), add = TRUE)
    saveRDS(item, temporary, version = 2)
    file.rename(temporary, path)
  }), error = function(e) NULL)
  invisible(NULL)
}
