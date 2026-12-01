snpPilotURL <- paste0("https://genekitr-china.oss-cn-shenzhen.aliyuncs.com",
                      "/info/gene/v2/staging/snp-pilot")

readSnpPilotManifest <- function(path, assembly) {
  index <- jsonlite::read_json(path)
  if (!identical(index$schema, 1L) || !identical(index$coverage, "pilot") ||
      !identical(index$assembly, assembly) || length(index$sha256) != 1L ||
      !is.character(index$sha256) || !grepl("^[0-9a-f]{64}$", index$sha256) ||
      length(index$bytes) != 1L || !is.numeric(index$bytes) ||
      !isTRUE(index$bytes > 0 && index$bytes <= 10 * 1024^2) ||
      length(index$ensembl_release) != 1L || !is.numeric(index$ensembl_release) ||
      !isTRUE(index$ensembl_release >= 1) ||
      length(index$date) != 1L || !is.character(index$date) ||
      !grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", index$date)) {
    stop("Invalid Genekitr SNP pilot manifest.", call. = FALSE)
  }
  index
}

loadSnpPilot <- local({
  active <- new.env(parent = emptyenv())

  function(assembly) {
    if (exists(assembly, envir = active, inherits = FALSE)) return(active[[assembly]])

    cache <- file.path(tools::R_user_dir("genekitr", "cache"), "snp-pilot", assembly)
    dir.create(cache, recursive = TRUE, showWarnings = FALSE)
    temp <- tempfile(".snp-pilot-", tmpdir = cache)
    dir.create(temp)
    on.exit(unlink(temp, recursive = TRUE), add = TRUE)
    root <- paste0(snpPilotURL, "/", assembly)

    verified <- function(path, index) {
      isTRUE(file.size(path) == index$bytes) &&
        identical(digest::digest(file = path, algo = "sha256"), index$sha256)
    }
    latest <- file.path(cache, "latest.json")
    download <- function(url, path) {
      curl::curl_download(url, path, quiet = TRUE,
                          handle = curl::new_handle(connecttimeout = 5, timeout = 20))
    }
    index <- tryCatch({
      pending <- file.path(temp, "latest.json")
      download(paste0(root, "/latest.json"), pending)
      manifest <- readSnpPilotManifest(pending, assembly)
      filename <- paste0(manifest$sha256, ".fst")
      disk <- file.path(cache, filename)
      if (!verified(disk, manifest)) {
        message("Downloading the Genekitr SNP pilot for ", assembly, ".")
        partial <- file.path(temp, filename)
        download(paste0(root, "/releases/", filename), partial)
        if (!verified(partial, manifest)) stop("Genekitr SNP pilot checksum failed.")
        if (!suppressWarnings(file.rename(partial, disk)) && !verified(disk, manifest)) {
          stop("Could not save the Genekitr SNP pilot.")
        }
      }
      suppressWarnings(file.rename(pending, latest))
      manifest
    }, error = function(error) {
      stored <- tryCatch(readSnpPilotManifest(latest, assembly), error = function(e) NULL)
      if (is.null(stored) || !verified(file.path(cache, paste0(stored$sha256, ".fst")), stored)) {
        stop("Could not load the Genekitr SNP pilot. ", conditionMessage(error), call. = FALSE)
      }
      message("Using a verified cached Genekitr SNP pilot for ", assembly, ".")
      stored
    })

    tab <- fst::read_fst(file.path(cache, paste0(index$sha256, ".fst")))
    columns <- setdiff(names(snpResultRow(1L, "rs1", assembly)), "input_row")
    if (!identical(names(tab), columns) || !nrow(tab) ||
        !all(tab$assembly %in% assembly) || !all(tab$ensembl_release %in% index$ensembl_release) ||
        !all(isSnpId(tab$input_rsid)) || !all(tab$status %in% "annotated")) {
      stop("Invalid Genekitr SNP pilot table.", call. = FALSE)
    }
    entry <- list(table = tab, rows = split(seq_len(nrow(tab)), tab$input_rsid), version = index)
    active[[assembly]] <- entry
    entry
  }
})

querySnpPilot <- function(id, assembly) {
  entry <- loadSnpPilot(assembly)
  selectSnpRows(entry$table, entry$rows, id, assembly, entry$version$ensembl_release)
}

selectSnpRows <- function(table, index, id, assembly, version) {
  keys <- trimws(id)
  rows <- unname(index[keys])
  counts <- lengths(rows)
  rows[counts == 0L] <- list(NA_integer_)
  tab <- table[unlist(rows, use.names = FALSE), , drop = FALSE]
  input_row <- rep(seq_along(id), lengths(rows))
  tab$input_rsid <- id[input_row]
  tab$assembly <- rep(assembly, nrow(tab))
  tab$ensembl_release <- rep(as.integer(version), nrow(tab))
  missing <- is.na(tab$status)
  tab$status[missing] <- ifelse(isSnpId(keys[input_row[missing]]), "not_covered", "invalid_id")
  data.frame(input_row = input_row, tab, row.names = NULL)
}
