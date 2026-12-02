fetchSnpGateway <- function(url, assembly, request = NULL) {
  action <- if (is.null(request)) "manifest" else "shards"
  endpoint <- paste(url, "v1", action, assembly, sep = "/")
  handle <- curl::new_handle(timeout = 20, connecttimeout = 5, followlocation = FALSE)
  headers <- list(Accept = "application/json")
  token <- Sys.getenv("GENEKITR_SNP_GATEWAY_TOKEN")
  if (nzchar(token)) {
    if (!startsWith(url, "https://") || !grepl("^[A-Za-z0-9+/=~.-]{32,128}$", token)) {
      stop("The Genekitr SNP gateway token requires HTTPS and a valid Bearer token.",
           call. = FALSE)
    }
    headers$Authorization <- paste("Bearer", token)
  }
  if (!is.null(request)) {
    headers[["Content-Type"]] <- "application/json"
    curl::handle_setopt(handle, postfields = as.character(request))
  }
  curl::handle_setheaders(handle, .list = headers)
  response <- curl::curl_fetch_memory(endpoint, handle = handle)
  if (response$status_code == 429L) {
    stop("Genekitr's SNP download allowance is exhausted. Previously cached variants can still be queried.",
         call. = FALSE)
  }
  if (response$status_code != 200L) {
    stop("The Genekitr SNP gateway returned HTTP ", response$status_code, ".", call. = FALSE)
  }
  jsonlite::fromJSON(rawToChar(response$content), simplifyVector = FALSE)
}

readSnpGatewayManifest <- function(manifest, assembly) {
  valid_shard <- function(shard) {
    is.list(shard) && isTRUE(shard$bytes > 0 && shard$bytes <= 256 * 1024) &&
      isTRUE(grepl("^[a-f0-9]{64}$", shard$sha256))
  }
  if (!is.list(manifest) || !identical(manifest$schema, 1L) ||
      !identical(manifest$assembly, assembly) || !identical(manifest$coverage, "pilot") ||
      !isTRUE(grepl("^[a-f0-9]{64}$", manifest$version)) ||
      !isTRUE(manifest$ensembl_release >= 1L) || !is.list(manifest$shards) ||
      !length(manifest$shards) || anyDuplicated(names(manifest$shards)) ||
      !all(grepl("^[a-f0-9]{2}$", names(manifest$shards))) ||
      !all(vapply(manifest$shards, valid_shard, logical(1)))) {
    stop("Invalid Genekitr SNP gateway manifest.", call. = FALSE)
  }
  manifest
}

querySnpGateway <- function(id, assembly, url) {
  if (!is.character(url) || !isTRUE(grepl("^https://[^/?#@[:space:]]+([/][^?#[:space:]]*)?$", url))) {
    stop("Set genekitr.snp_gateway_url to the HTTPS address of the SNP gateway.", call. = FALSE)
  }
  url <- sub("/+$", "", url)
  cache <- file.path(tools::R_user_dir("genekitr", "cache"), "snp-gateway",
                     digest::digest(url, algo = "sha256", serialize = FALSE), assembly)
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  latest <- file.path(cache, "latest.json")
  has_local <- file.exists(latest)
  if (has_local) {
    manifest <- readSnpGatewayManifest(jsonlite::read_json(latest), assembly)
  } else {
    manifest <- readSnpGatewayManifest(fetchSnpGateway(url, assembly), assembly)
  }

  save_manifest <- function(index) {
    temp <- tempfile(".manifest-", tmpdir = cache)
    on.exit(unlink(temp), add = TRUE)
    jsonlite::write_json(index, temp, auto_unbox = TRUE)
    if (!suppressWarnings(file.rename(temp, latest))) {
      stop("Could not save the SNP gateway manifest.", call. = FALSE)
    }
  }
  if (!has_local) save_manifest(manifest)

  key <- trimws(id)
  keys <- unique(key[isSnpId(key)])
  partition <- vapply(keys, function(rsid) {
    substr(digest::digest(rsid, algo = "sha256", serialize = FALSE), 1L, 2L)
  }, character(1))
  cache_paths <- function(index) {
    shards <- intersect(partition, names(index$shards))
    paths <- if (length(shards)) file.path(cache, index$version, paste0(shards, ".fst")) else character()
    stats::setNames(paths, shards)
  }
  verified <- function(key) {
    spec <- manifest$shards[[key]]
    isTRUE(file.size(paths[[key]]) == spec$bytes) &&
      identical(digest::digest(file = paths[[key]], algo = "sha256"), spec$sha256)
  }
  paths <- cache_paths(manifest)
  missing <- names(paths)[!vapply(names(paths), verified, logical(1))]
  if (has_local && length(missing)) {
    fresh <- readSnpGatewayManifest(fetchSnpGateway(url, assembly), assembly)
    if (!identical(fresh$version, manifest$version)) {
      manifest <- fresh
      save_manifest(manifest)
      paths <- cache_paths(manifest)
      missing <- names(paths)[!vapply(names(paths), verified, logical(1))]
    }
  }
  directory <- file.path(cache, manifest$version)
  dir.create(directory, showWarnings = FALSE)
  save_shard <- function(key, data) {
    partial <- tempfile(".shard-", tmpdir = directory)
    on.exit(unlink(partial), add = TRUE)
    spec <- manifest$shards[[key]]
    if (length(data) != spec$bytes ||
        !identical(digest::digest(data, algo = "sha256", serialize = FALSE), spec$sha256)) {
      stop("Genekitr SNP shard checksum failed.", call. = FALSE)
    }
    writeBin(data, partial)
    if (!suppressWarnings(file.rename(partial, paths[[key]])) && !verified(key)) {
      stop("Could not save a SNP shard to the local cache.", call. = FALSE)
    }
  }
  for (batch in split(missing, ceiling(seq_along(missing) / 8))) {
    request <- jsonlite::toJSON(list(version = jsonlite::unbox(manifest$version), shards = batch))
    response <- fetchSnpGateway(url, assembly, request)$shards
    if (!identical(sort(names(response)), sort(batch))) {
      stop("The Genekitr SNP gateway returned incorrect shard keys.", call. = FALSE)
    }
    for (key in batch) save_shard(key, jsonlite::base64_dec(response[[key]]))
  }
  if (length(paths)) {
    table <- do.call(rbind, lapply(paths, fst::read_fst))
  } else {
    table <- snpResultRow(1L, NA_character_, assembly)[FALSE, -1L]
  }
  result <- selectSnpRows(table, split(seq_len(nrow(table)), table$input_rsid),
                          id, assembly, manifest$ensembl_release)
  # An existing shard can lack an ID added in a newer release.
  manifest_age <- difftime(Sys.time(), file.mtime(latest), units = "hours")
  if (has_local && !length(missing) && any(result$status == "not_covered") &&
      isTRUE(manifest_age >= 24)) {
    fresh <- tryCatch(readSnpGatewayManifest(fetchSnpGateway(url, assembly), assembly),
                      error = function(e) NULL)
    if (!is.null(fresh)) {
      save_manifest(fresh)
      if (!identical(fresh$version, manifest$version)) {
        return(querySnpGateway(id, assembly, url))
      }
    }
  }
  result
}

queryStagedSnp <- function(id, assembly, url) {
  if (!isTRUE(getOption("genekitr.snp_pilot"))) return(querySnpGateway(id, assembly, url))

  pilot <- tryCatch(querySnpPilot(id, assembly), error = function(e) NULL)
  if (is.null(pilot)) return(querySnpGateway(id, assembly, url))
  missing <- unique(pilot$input_row[pilot$status == "not_covered"])
  if (!length(missing)) return(pilot)

  remaining <- querySnpGateway(id[missing], assembly, url)
  if (!identical(unique(pilot$ensembl_release), unique(remaining$ensembl_release))) {
    return(querySnpGateway(id, assembly, url))
  }
  remaining$input_row <- missing[remaining$input_row]
  combined <- rbind(pilot[!pilot$input_row %in% missing, , drop = FALSE], remaining)
  combined[order(combined$input_row), , drop = FALSE]
}
