#' Annotate dbSNP reference SNP identifiers
#'
#' @param rsid Character vector of dbSNP rsIDs, such as `"rs429358"`.
#' @param cache_dir Directory for versioned annotation records. Set to NULL
#'   to disable disk caching.
#' @param org Human (`"hs"`) or mouse (`"mouse"`), including the organism
#'   aliases accepted by \code{genInfo()}.
#' @param hgVersion Human genome assembly, `"v38"` (GRCh38) or `"v19"` (GRCh37).
#'   Mouse uses GRCm39.
#' @return A data frame with the original input and its row index, the resolved
#'   rsID, assembly, positions, alleles, genes, features and consequence terms.
#'   Multiple rows may describe a single input. The table also includes the
#'   Ensembl release and a status (`annotated`, `not_found`, `withdrawn` or
#'   `invalid_id`).
#' @details Sends rsIDs to Ensembl VEP for annotation and uses the NCBI dbSNP
#'   RefSNP service to resolve historical human IDs when needed. `not_found`
#'   means that no VEP annotation was available on the selected assembly. A
#'   resolved ID may still be returned for an unannotated human variant.
#' @importFrom rlang %||%
#' @export
#' @examples
#' \donttest{
#' annotateSnp(c("rs429358", "rs630496"))
#' }
annotateSnp <- function(rsid, cache_dir = file.path(tools::R_user_dir("genekitr", "cache"), "vep"),
                        org = "hs", hgVersion = c("v38", "v19")) {
  if (!is.character(rsid) || !is.null(dim(rsid))) {
    stop("'rsid' must be a character vector.", call. = FALSE)
  }
  hgVersion <- match.arg(hgVersion)
  assembly <- snpAssembly(org, hgVersion)
  human <- assembly != "GRCm39"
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
        do.call(rbind, lapply(features[[j]], function(feature) {
          snpResultRow(i, rsid[i], assembly, record$current, variant, feature, feature_types[[j]], release)
        }))
      }))
    }))
  })
  if (!length(rows)) return(snpResultRow(0L, NA_character_, assembly)[integer(), ])
  result <- do.call(rbind, rows)
  rownames(result) <- NULL
  result
}

snpAssembly <- function(org, hgVersion) {
  org <- mapEnsOrg(tolower(org))
  if (!org %in% c("hsapiens", "mmusculus")) {
    stop("SNP annotation is available for human and mouse.", call. = FALSE)
  }
  human <- org == "hsapiens"
  if (!human && hgVersion == "v19") {
    stop("'hgVersion = \"v19\"' is available for human SNPs only.", call. = FALSE)
  }
  if (!human) "GRCm39" else if (hgVersion == "v19") "GRCh37" else "GRCh38"
}

isSnpId <- function(id) {
  grepl("^rs[1-9][0-9]*$", id)
}

querySnpVep <- function(ids, endpoint, assembly) {
  records <- stats::setNames(vector("list", length(ids)), ids)
  batches <- split(ids, ceiling(seq_along(ids) / 100))
  for (batch in batches) {
    response <- snpJson(endpoint, list(ids = batch))
    inputs <- vapply(response, function(record) tolower(record$input), character(1))
    if (any(!inputs %in% batch) ||
        any(!vapply(response, function(record) identical(record$assembly_name, assembly), logical(1)))) {
      stop("Unexpected SNP response from Ensembl VEP for ", assembly, ".", call. = FALSE)
    }
    for (key in batch) records[key] <- list(response[inputs == key])
  }
  records
}

snpJson <- function(url, body = NULL, allow_missing = FALSE) {
  handle <- curl::new_handle(timeout = 60, connecttimeout = 15)
  curl::handle_setheaders(handle, Accept = "application/json", "Content-Type" = "application/json")
  if (!is.null(body)) {
    curl::handle_setopt(handle, postfields = jsonlite::toJSON(body, auto_unbox = FALSE))
  }
  response <- curl::curl_fetch_memory(url, handle)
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
                         feature = NULL, feature_type = NA_character_, release = NA_integer_,
                         status = "annotated") {
  consequences <- if (is.null(feature)) variant$most_severe_consequence else
    unlist(feature$consequence_terms, use.names = FALSE)
  data.frame(input_row = row, input_rsid = input, rsid = current %||% NA_character_,
             assembly = assembly, chromosome = variant$seq_region_name %||% NA_character_,
             start = variant$start %||% NA_integer_, end = variant$end %||% NA_integer_,
             alleles = variant$allele_string %||% NA_character_,
             variant_allele = feature$variant_allele %||% NA_character_,
             gene = feature$gene_symbol %||% NA_character_, gene_id = feature$gene_id %||% NA_character_,
             transcript = feature$transcript_id %||% NA_character_,
             consequence = consequences %||% NA_character_, ensembl_release = release,
             status = status, feature_type = feature_type)
}
