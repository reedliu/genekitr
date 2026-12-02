speciesAnnotationCatalog <- local({
  catalogs <- list()
  function(url, cache) {
    if (url %in% names(catalogs)) return(catalogs[[url]])
    dir.create(cache, recursive = TRUE, showWarnings = FALSE)
    saved <- file.path(cache, "latest.json")
    pending <- tempfile("species-", tmpdir = cache)
    on.exit(unlink(pending))
    readCatalog <- function(path) {
      catalog <- jsonlite::read_json(path)
      if (!length(catalog) || is.null(names(catalog))) stop("Invalid species annotation catalog.")
      catalog
    }
    catalog <- tryCatch({
      downloadEntrezFile(url, pending)
      catalog <- readCatalog(pending)
      suppressWarnings(file.rename(pending, saved))
      catalog
    }, error = function(e) {
      if (file.exists(saved)) {
        message("Could not refresh the species annotation catalog. Using the cached catalog.")
        readCatalog(saved)
      } else {
        message("Could not load the species annotation catalog. Using the legacy annotation.")
        NULL
      }
    })
    catalogs[url] <<- list(catalog)
    catalog
  }
})

speciesAnnotation <- local({
  loaded <- NULL
  function(org, hgVersion) {
    shared_url <- getOption("genekitr.annotation_manifest_url")
    if (hgVersion != "v38" || !is.character(shared_url) || length(shared_url) != 1L ||
        is.na(shared_url) || !grepl("^https://[^?#[:space:]]+/genes/latest\\.json$", shared_url)) {
      return(NULL)
    }
    prefix <- sub("/genes/latest\\.json$", "/species/", shared_url)
    url <- paste0(prefix, "latest.json")
    cache <- file.path(tools::R_user_dir("genekitr", "cache"), "species",
                       digest::digest(url, algo = "sha256", serialize = FALSE))
    version <- speciesAnnotationCatalog(url, cache)[[org]]
    if (is.null(version)) return(NULL)
    fields <- c("date", "version", "md5")
    patterns <- c("^\\d{4}-\\d{2}-\\d{2}$", "^[0-9a-f]{12}$", "^[0-9a-f]{32}$")
    valid <- vapply(seq_along(fields), function(i) {
      value <- version[[fields[i]]]
      is.character(value) && length(value) == 1L && !is.na(value) && grepl(patterns[i], value)
    }, logical(1))
    if (!all(valid) || version$version != substr(version$md5, 1L, 12L)) {
      stop("Invalid published species annotation version.", call. = FALSE)
    }

    release <- paste(version$date, version$md5, sep = "-")
    directory <- file.path(cache, org)
    path <- file.path(directory, paste0(release, ".fst"))
    state <- file.info(path)[c("size", "mtime", "ctime")]
    if (!identical(loaded$path, path) || !identical(loaded$state, state)) {
      verify <- function(file) identical(unname(tools::md5sum(file)), version$md5)
      if (!file.exists(path) || !verify(path)) {
        message("Downloading the Genekitr annotation for ", org, ". This may take a moment.")
        dir.create(directory, recursive = TRUE, showWarnings = FALSE)
        temp <- tempfile("annotation-", tmpdir = directory)
        on.exit(unlink(temp), add = TRUE)
        downloadEntrezFile(paste0(prefix, "releases/", org, "/", release, "/annotation.fst"), temp)
        if (!verify(temp)) stop("Published species annotation checksum failed.", call. = FALSE)
        if (!suppressWarnings(file.rename(temp, path)) && !verify(path)) {
          stop("Could not save the species annotation to the cache.", call. = FALSE)
        }
      }
      message("Loading the Genekitr annotation for ", org, " into memory.")
      data <- fst::read.fst(path)
      columns <- c("symbol", "ensembl", "entrezid", "uniprot", "ncbi_alias", "ensembl_alias")
      index <- lapply(intersect(columns, names(data)), function(column) {
        values <- strsplit(as.character(data[[column]]), "; ", fixed = TRUE)
        key <- trimws(unlist(values, use.names = FALSE))
        records <- rep.int(seq_len(nrow(data)), lengths(values))
        keep <- !is.na(key) & nzchar(key)
        data.frame(key = key[keep], record = records[keep],
                   type = rep(column, sum(keep)), stringsAsFactors = FALSE)
      })
      index <- do.call(rbind, index)
      if (is.null(index) || !nrow(index)) stop("No identifiers found in the species annotation.")
      index$token <- tolower(replace_greek(index$key))
      loaded <<- list(path = path, state = file.info(path)[c("size", "mtime", "ctime")],
                      data = data, index = index)
    }
    reportAnnotationVersion(paste0("species annotation (", org, ")"), version)
    list(data = loaded$data, index = loaded$index, version = version)
  }
})

querySpeciesAnnotation <- function(snapshot, id, unique_only, keep_na, targets = NULL,
                                   addinfo = FALSE, addname = FALSE) {
  data <- snapshot$data
  if (is.null(id) && is.null(targets)) {
    attr(data, "annotation_version") <- snapshot$version
    return(data)
  }

  summary_columns <- character()
  if (!is.null(targets)) {
    for (column in setdiff(targets, names(data))) data[[column]] <- rep(NA_character_, nrow(data))
    if (addinfo) {
      summary_columns <- c("summary", intersect("summary_source", names(data)))
      if (!"summary_source" %in% summary_columns) data$summary <- refseqSummary(data)
    }
    if (addname) {
      data$gene_name <- annotationText(data, "gene_name")
      summary_columns <- c(summary_columns, "gene_name")
    }
    data <- data[c(targets, summary_columns)]
  }
  id <- as.character(id)
  tokens <- tolower(replace_greek(trimws(id)))
  rows <- which(!is.na(tokens) & nzchar(tokens))
  direct <- merge(data.frame(row = rows, token = tokens[rows]), snapshot$index,
                  by = "token", sort = FALSE)
  versioned <- rows[grepl("\\.[0-9]+$", tokens[rows]) & !rows %in% direct$row]
  ensembl <- snapshot$index$type == "ensembl"
  stable <- merge(
    data.frame(row = versioned, token = sub("\\.[0-9]+$", "", tokens[versioned])),
    snapshot$index[ensembl, ], by = "token", sort = FALSE
  )
  hits <- rbind(direct, stable)
  canonical <- !hits$type %in% c("ensembl_alias", "ncbi_alias")
  exact <- replace_greek(hits$key) == replace_greek(trimws(id[hits$row]))
  rank <- 2L * !exact + !canonical
  by_rank <- order(rank)
  best <- by_rank[!duplicated(hits$row[by_rank])]
  priority <- rep.int(NA_integer_, length(id))
  priority[hits$row[best]] <- rank[best]
  hits <- unique(hits[rank == priority[hits$row], c("row", "record")])

  matched <- data[hits$record, , drop = FALSE]
  result <- data.frame(row = hits$row, matched, row.names = NULL)
  result <- if (length(summary_columns)) {
    collapseMappedSummary(result, c("row", targets), summary_columns)
  } else {
    unique(result)
  }
  if (!is.null(targets)) {
    present <- !is.na(result[targets]) & result[targets] != ""
    result <- result[rowSums(present, na.rm = TRUE) > 0L, , drop = FALSE]
  }
  if (unique_only) {
    counts <- tabulate(result$row, nbins = length(id))
    result <- result[counts[result$row] == 1L, , drop = FALSE]
  }
  if (keep_na) {
    missing <- setdiff(seq_along(id), result$row)
    blank <- result[rep(NA_integer_, length(missing)), , drop = FALSE]
    blank$row <- missing
    result <- rbind(result, blank)
  }
  result <- result[order(result$row), , drop = FALSE]
  values <- lapply(result[setdiff(names(result), "row")], as.character)
  result <- data.frame(input_id = id[result$row], values, row.names = NULL, check.names = FALSE)
  attr(result, "annotation_version") <- snapshot$version
  result
}
