#' Look up variants by rsID
#'
#' Find the assembly, alleles and reported gene consequences of dbSNP variants.
#' @param rsid Character vector of dbSNP rsIDs, such as \code{"rs429358"}.
#' @param cache_dir Directory for versioned annotation records. Set to NULL
#'   to disable disk caching.
#' @param org Human (\code{"hs"}) or mouse (\code{"mouse"}), including the organism
#'   aliases accepted by \code{genInfo()}.
#' @param hgVersion Human genome assembly, \code{"v38"} (GRCh38) or \code{"v19"} (GRCh37).
#'   Mouse uses GRCm39.
#' @return A data frame with one row per reported placement or consequence. Read
#'   \code{rsid} for the resolved ID and \code{status} for the lookup outcome. A variant
#'   can affect more than one transcript.
#' @details Sends rsIDs to Ensembl VEP for annotation and uses the NCBI dbSNP
#'   RefSNP service to resolve historical human IDs when needed. \code{not_found}
#'   means that no VEP annotation was available on the selected assembly. A
#'   resolved ID may still be returned for an unannotated human variant.
#'   Large queries send batches concurrently. Cached annotations are reused
#'   for the current Ensembl release and reference assembly.
#' @importFrom rlang %||%
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#annotatesnp}{Online function guide}
#' @export
#' @examples
#' \donttest{
#' annotateSnp("rs429358")
#' }
annotateSnp <- function(rsid, cache_dir = file.path(tools::R_user_dir("genekitr", "cache"), "vep"),
                        org = "hs", hgVersion = c("v38", "v19")) {
  if (!is.character(rsid) || !is.null(dim(rsid))) {
    stop("'rsid' must be a character vector.", call. = FALSE)
  }
  hgVersion <- match.arg(hgVersion)
  org <- mapEnsOrg(tolower(org))
  if (!org %in% c("hsapiens", "mmusculus")) {
    stop("SNP annotation is available for human and mouse.", call. = FALSE)
  }
  human <- org == "hsapiens"
  if (!human && hgVersion == "v19") {
    stop("'hgVersion = \"v19\"' is available for human SNPs only.", call. = FALSE)
  }
  assembly <- if (!human) "GRCm39" else if (hgVersion == "v19") "GRCh37" else "GRCh38"
  site <- if (assembly == "GRCh37") "https://grch37.rest.ensembl.org" else "https://rest.ensembl.org"
  endpoint <- paste0(site, "/vep/", if (human) "human" else "mouse", "/id")

  normalized <- tolower(trimws(rsid))
  valid <- isSnpId(normalized)
  ids <- unique(normalized[valid])
  release <- NA_integer_
  records <- stats::setNames(vector("list", length(ids)), ids)
  if (length(ids)) {
    releases <- unlist(snpJson(paste0(site, "/info/data"))$releases, use.names = FALSE)
    if (length(releases) != 1L || !is.numeric(releases) || is.na(releases) || releases < 1L) {
      stop("Unable to identify the Ensembl release for SNP annotation.", call. = FALSE)
    }
    release <- as.integer(releases)
    if (!is.null(cache_dir)) {
      cache_dir <- file.path(cache_dir, paste0(assembly, "-", release), "refsnps")
      dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
      for (key in ids) {
        path <- file.path(cache_dir, paste0(key, ".json"))
        if (file.exists(path)) {
          entry <- tryCatch(jsonlite::read_json(path), error = function(e) NULL)
          if (is.list(entry) && isTRUE(isSnpId(entry$current)) && length(entry$variants)) {
            records[[key]] <- entry
          }
        }
      }
    }
  }

  missing <- ids[lengths(records) == 0L]
  candidates <- querySnpVep(missing, endpoint, assembly)
  resolved <- lapply(missing, function(key) {
    variants <- candidates[[key]]
    if (human) return(currentSnpId(key, variants))
    list(current = if (length(variants)) key else NA_character_, withdrawn = FALSE)
  })
  current_ids <- vapply(resolved, function(record) record$current, character(1))
  merged <- setdiff(unique(current_ids[!is.na(current_ids)]), missing)
  merged <- setdiff(merged, ids[lengths(records) > 0L])
  candidates <- c(candidates, querySnpVep(merged, endpoint, assembly))

  for (i in seq_along(missing)) {
    key <- missing[[i]]
    entry <- resolved[[i]]
    current <- entry$current
    if (!is.na(current)) {
      entry$variants <- candidates[[current]] %||% records[[current]]$variants
    }
    records[[key]] <- entry
    if (!is.null(cache_dir) && length(entry$variants)) {
      path <- file.path(cache_dir, paste0(key, ".json"))
      tmp <- tempfile(".vep-", tmpdir = cache_dir)
      tryCatch({
        jsonlite::write_json(entry, tmp, auto_unbox = TRUE)
        suppressWarnings(file.rename(tmp, path))
      }, error = function(e) NULL, finally = unlink(tmp))
    }
  }

  rows <- lapply(seq_along(rsid), function(i) {
    record <- if (valid[i]) records[[normalized[i]]] else NULL
    if (!length(record$variants)) {
      status <- if (!valid[i]) "invalid_id" else if (isTRUE(record$withdrawn)) "withdrawn" else "not_found"
      return(snpResultRow(i, rsid[i], assembly, record$current, release = release, status = status))
    }
    do.call(rbind, lapply(record$variants, function(variant) {
      feature_types <- c("transcript", "intergenic", "regulatory_feature", "motif_feature")
      features <- variant[paste0(feature_types, "_consequences")]
      if (!any(lengths(features))) {
        return(snpResultRow(i, rsid[i], assembly, record$current, variant, release = release))
      }
      do.call(rbind, lapply(seq_along(features), function(j) {
        if (length(features[[j]])) {
          snpResultRow(i, rsid[i], assembly, record$current, variant, features[[j]], feature_types[[j]], release)
        }
      }))
    }))
  })
  if (!length(rows)) return(snpResultRow(0L, NA_character_, assembly)[integer(), ])
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

isSnpId <- function(id) {
  grepl("^rs[1-9][0-9]*$", id)
}

querySnpVep <- function(ids, endpoint, assembly) {
  records <- stats::setNames(vector("list", length(ids)), ids)
  batches <- split(ids, ceiling(seq_along(ids) / 100))
  pool <- if (length(batches) > 1L) curl::new_pool(total_con = 3L, host_con = 3L, multiplex = FALSE)
  indices <- seq_along(batches)
  for (wave in split(indices, ceiling(indices / 3L))) {
    requests <- lapply(batches[wave], function(batch) list(ids = batch))
    responses <- if (length(wave) == 1L) list(snpJson(endpoint, requests[[1L]])) else
      snpVepWave(endpoint, requests, pool)
    for (i in seq_along(wave)) {
      batch <- batches[[wave[i]]]
      response <- responses[[i]]
      inputs <- vapply(response, function(record) tolower(record$input), character(1))
      if (any(!inputs %in% batch) ||
          any(!vapply(response, function(record) identical(record$assembly_name, assembly), logical(1)))) {
        stop("Unexpected SNP response from Ensembl VEP for ", assembly, ".", call. = FALSE)
      }
      by_id <- split(response, inputs)
      records[batch] <- unname(by_id[batch])
    }
  }
  records
}

snpVepWave <- function(endpoint, requests, pool) {
  handles <- lapply(requests, snpHandle)
  on.exit(invisible(lapply(handles, curl::multi_cancel)))
  replies <- vector("list", length(handles))
  for (i in seq_along(handles)) {
    local({
      index <- i
      curl::curl_fetch_multi(endpoint, handle = handles[[index]], pool = pool,
        done = function(response) replies[[index]] <<- response,
        fail = function(message) replies[[index]] <<- list(error = message))
    })
  }
  curl::multi_run(pool = pool)
  status <- vapply(replies, function(response) response$status_code %||% NA_integer_, integer(1L))
  if (any(status == 429L, na.rm = TRUE)) {
    stop("Ensembl VEP is rate-limiting SNP queries (HTTP 429). Try again later.", call. = FALSE)
  }
  lapply(seq_along(replies), function(i) {
    # Retry only transient failures, sequentially to reduce pressure on Ensembl.
    if (is.na(status[i]) || status[i] %in% c(408L, 500L, 502L, 503L, 504L)) {
      return(snpJson(endpoint, requests[[i]]))
    }
    snpDecode(replies[[i]], endpoint, requests[[i]])
  })
}

snpHandle <- function(body = NULL) {
  handle <- curl::new_handle(timeout = 60, connecttimeout = 15, accept_encoding = "")
  curl::handle_setheaders(handle, Accept = "application/json", "Content-Type" = "application/json")
  if (!is.null(body)) {
    curl::handle_setopt(handle, postfields = jsonlite::toJSON(body, auto_unbox = FALSE))
  }
  handle
}

snpJson <- function(url, body = NULL, allow_missing = FALSE) {
  snpDecode(curl::curl_fetch_memory(url, snpHandle(body)), url, body, allow_missing)
}

snpDecode <- function(response, url, body, allow_missing = FALSE) {
  if (allow_missing && response$status_code == 404L) return(NULL)
  if (response$status_code == 400L && length(body$ids)) {
    detail <- tryCatch(jsonlite::fromJSON(rawToChar(response$content))$error,
                       error = function(e) NULL)
    # VEP returns this error when none of the requested IDs can be annotated.
    if (isTRUE(detail %in% paste0("No variant found with ID '", body$ids, "'"))) {
      return(list())
    }
  }
  if (response$status_code != 200L) {
    stop("SNP annotation service returned HTTP ", response$status_code, " (", url, ").", call. = FALSE)
  }
  jsonlite::fromJSON(rawToChar(response$content), simplifyVector = FALSE)
}

currentSnpId <- function(id, variants) {
  colocated <- unlist(lapply(variants, function(record) {
    vapply(record$colocated_variants, function(hit) hit$id, character(1))
  }), use.names = FALSE)
  if (id %in% colocated) return(list(current = id, withdrawn = FALSE))

  visited <- character()
  repeat {
    if (id %in% visited) stop("A cycle was found in the dbSNP merge history.", call. = FALSE)
    visited <- c(visited, id)
    url <- paste0("https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/", substring(id, 3L))
    record <- snpJson(url, allow_missing = TRUE)
    if (is.null(record)) return(list(current = NA_character_, withdrawn = FALSE))
    if (!is.null(record$withdrawn_snapshot_data)) {
      return(list(current = NA_character_, withdrawn = TRUE))
    }
    if (!is.null(record$primary_snapshot_data)) return(list(current = id, withdrawn = FALSE))
    merged <- unlist(record$merged_snapshot_data$merged_into, use.names = FALSE)
    if (length(merged) != 1L || !grepl("^[1-9][0-9]*$", merged)) {
      stop("Unable to resolve the dbSNP record for ", id, ".", call. = FALSE)
    }
    id <- paste0("rs", merged)
  }
}

snpResultRow <- function(row, input, assembly, current = NULL, variant = list(),
                         features = NULL, feature_type = NA_character_, release = NA_integer_,
                         status = "annotated") {
  if (is.null(features)) {
    consequences <- variant$most_severe_consequence %||% NA_character_
    field <- function(name) NA_character_
  } else {
    terms <- lapply(features, function(feature) {
      unlist(feature$consequence_terms, use.names = FALSE) %||% NA_character_
    })
    consequences <- unlist(terms, use.names = FALSE)
    index <- rep(seq_along(features), lengths(terms))
    field <- function(name) vapply(features, function(feature) feature[[name]] %||% NA_character_,
                                   character(1L))[index]
  }
  data.frame(input_row = row, input_rsid = input, rsid = current %||% NA_character_,
             assembly = assembly, chromosome = variant$seq_region_name %||% NA_character_,
             start = variant$start %||% NA_integer_, end = variant$end %||% NA_integer_,
             alleles = variant$allele_string %||% NA_character_,
             variant_allele = field("variant_allele"), gene = field("gene_symbol"),
             gene_id = field("gene_id"), transcript = field("transcript_id"),
             consequence = consequences, ensembl_release = release,
             status = status, feature_type = feature_type)
}
