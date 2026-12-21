# Reuse the verified snapshot across batches in an R session.
loadEntrezReference <- local({
  cached <- NULL
  function(path, verified = FALSE) {
    if (!is.character(path) || length(path) != 1L || is.na(path) || !file.exists(path)) {
      stop("Supply a readable Entrez reference TSV or TSV.GZ.", call. = FALSE)
    }
    locale <- Sys.getlocale("LC_CTYPE")
    # The published resolver verifies the files before returning a new cache entry.
    state <- entrezFileState(path)
    if (verified && identical(locale, cached$snapshot$locale) &&
        identical(state, cached$state)) return(cached)
    checksum <- unname(tools::md5sum(path))
    if (is.na(checksum)) stop("Supply a readable Entrez reference TSV or TSV.GZ.", call. = FALSE)
    snapshot <- list(path = path, checksum = checksum, locale = locale)
    if (identical(snapshot, cached$snapshot)) {
      cached$state <<- state
      return(cached)
    }
    message("Loading the Genekitr Entrez reference into memory. This may take a moment.")
    ref <- utils::read.delim(path, colClasses = "character", na.strings = "",
                             check.names = FALSE, comment.char = "")
    required <- c("organism", "key", "entrezid", "kind", "source", "record")
    if (!identical(names(ref), required) || anyNA(ref[setdiff(required, "entrezid")]) ||
        any(!nzchar(trimws(ref$key))) || any(!ref$organism %in% names(entrezEnsemblPrefixes)) ||
        any(!ref$kind %in% c("ensembl", "entrezid", "symbol", "previous", "alias", "uniprot")) ||
        any(!is.na(ref$entrezid) & !grepl("^[0-9]+$", ref$entrezid))) {
      stop("Invalid Entrez reference schema.", call. = FALSE)
    }
    if (!identical(checksum, unname(tools::md5sum(path)))) {
      stop("Entrez reference changed while it was being read.", call. = FALSE)
    }
    ref$token <- tolower(ref$key)
    tables <- split(ref[setdiff(names(ref), "organism")], ref$organism)
    cached <<- list(snapshot = snapshot, state = state, tables = tables,
                    indices = new.env(parent = emptyenv()),
                    protein_releases = lapply(tables, function(ref) unique(ref$record[ref$kind == "uniprot"])))
    cached
  }
})

# The verified snapshot owns this index. Index rows, not selected targets:
# aliases, ties and cross-references must all reach the evidence rules.
entrezLookup <- function(reference, org, rows, token) {
  ref <- reference$tables[[org]]
  index <- reference$indices[[org]]
  if (is.null(index)) {
    keys <- unique(ref$token)
    index <- list(keys = keys, code = match(ref$token, keys))
    reference$indices[[org]] <- index
  }
  # Replace the join keys, keeping every reference row in its original
  # position so base merge retains the same order among tied evidence.
  ref$token <- index$code
  query <- data.frame(row = rows, token = fastmatch::fmatch(token, index$keys, nomatch = 0L))
  merge(query, ref, by = "token", sort = FALSE)
}

isUniProtAccession <- function(id) {
  grepl("^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$",
        toupper(trimws(as.character(id))), perl = TRUE)
}

# A row-preserving lookup against human or mouse nomenclature and NCBI Gene.
evidenceEntrez <- function(id, path, org, unique_only, keep_na, use_orgdb, ensembl_id,
                           symbol_conflicts, alias_policy, target = "entrezid", release = NULL,
                           summaries = NULL) {
  reference <- loadEntrezReference(path, verified = !is.null(release))
  ref <- reference$tables[[org]]
  if (is.null(ref)) stop("The Entrez reference does not contain this species.", call. = FALSE)
  version <- annotationReferenceVersion(path, reference$snapshot$checksum)
  if (is.null(release)) {
    reportAnnotationVersion(paste0("Entrez reference (", org, ")"), version)
  } else {
    reportAnnotationVersion(paste0("shared gene annotation (", org, ")"), release)
  }
  protein_releases <- reference$protein_releases[[org]]
  if (target == "uniprot" && !length(protein_releases)) {
    stop("Select a reference containing UniProtKB mappings.", call. = FALSE)
  }
  if (length(protein_releases)) {
    message("UniProtKB release ", paste(protein_releases, collapse = ", "), ".")
  }
  proteins <- if (target == "uniprot") {
    ref[ref$kind == "uniprot", c("key", "entrezid", "record"), drop = FALSE]
  }
  id <- as.character(id)
  input_rows <- seq_along(id)
  if (is.null(ensembl_id)) ensembl_id <- rep(NA_character_, length(id))
  if (!is.character(ensembl_id) || !is.null(dim(ensembl_id)) ||
      length(ensembl_id) != length(id)) {
    stop("'ensembl_id' must be a character vector aligned with 'id'.", call. = FALSE)
  }
  supplied <- !is.na(ensembl_id) & nzchar(trimws(ensembl_id))
  valid_anchor <- supplied
  if (any(supplied)) valid_anchor[supplied] <- isOrgDbEnsemblGene(ensembl_id[supplied], org)
  anchor_rows <- which(valid_anchor)
  query <- trimws(c(id, ensembl_id[anchor_rows]))
  valid <- which(!is.na(query) & nzchar(query))
  upper <- toupper(query)
  prefix <- entrezEnsemblPrefixes[[org]]
  ensembl <- grepl(paste0("^", prefix, "[0-9]+(\\.[0-9]+)?$"), upper, perl = TRUE)
  entrez <- grepl("^[0-9]+$", query, perl = TRUE)
  foreign <- !ensembl & grepl("^ENS[A-Z]*G[0-9]+(\\.[0-9]+)?$", upper, perl = TRUE)
  lookup_rows <- valid[!foreign[valid]]
  query[ensembl] <- sub("\\.[0-9]+$", "", upper[ensembl], perl = TRUE)
  hits <- entrezLookup(reference, org, lookup_rows, tolower(query[lookup_rows]))
  exact <- hits$key == query[hits$row]
  stable <- hits$kind == "ensembl"
  protein <- hits$kind == "uniprot"
  historical <- exact & hits$kind %in% c("previous", "alias")
  keep <- (ensembl[hits$row] & (stable | historical)) |
    (entrez[hits$row] & hits$kind == "entrezid") |
    (!ensembl[hits$row] & !entrez[hits$row] & !hits$kind %in% c("ensembl", "entrezid"))
  hits$priority <- rep(6L, nrow(hits))
  hits$priority[exact] <- 4L
  hits$priority[exact & hits$kind == "previous"] <- 3L
  current <- exact & hits$kind == "symbol"
  hits$priority[current] <- 1L
  if (symbol_conflicts != "abstain") {
    hits$priority[current & hits$source == "NCBI"] <- 2L
  }
  hits$priority[stable] <- 2L
  hits$priority[protein] <- 1L
  hits$priority[(stable & hits$source == "NCBI") | hits$kind == "entrezid"] <- 1L
  if (alias_policy == "nomenclature" && org %in% c("hsapiens", "mmusculus")) {
    authority <- unname(c(hsapiens = "HGNC", mmusculus = "MGI")[org])
    official_symbol <- hits$row[keep & current & hits$source == authority]
    exact_aliases <- keep & historical & hits$source == authority & !ensembl[hits$row] &
      !hits$row %in% official_symbol
    # Preserve exact previous symbols and aliases at the same tier when the
    # nomenclature authority has no exact current symbol for the query.
    hits$priority[exact_aliases] <- 1L
  }
  columns <- c("row", "key", "entrezid", "kind", "source", "record", "priority")
  candidates <- hits[keep, columns, drop = FALSE]
  current_targets <- dplyr::distinct(hits[keep & current & !is.na(hits$entrezid),
                                 c("row", "entrezid"), drop = FALSE])
  disagrees <- current_targets$row[duplicated(current_targets$row)]

  history <- NULL
  if (!is.null(release) && org %in% c("hsapiens", "mmusculus")) {
    retired <- setdiff(which(entrez), candidates$row)
    if (length(retired)) {
      history <- replacedGeneIds(query, retired, ref, org, release$date)
      if (nrow(history)) {
        extra <- data.frame(row = history$row, key = history$old, entrezid = history$current,
                            kind = "replacement", source = "NCBI gene_history",
                            record = history$chain, priority = 1L)
        candidates <- rbind(candidates, extra)
      }
    }
  }
  orgdb <- NULL
  if (use_orgdb && length(lookup_rows)) {
    lookup_rows <- lookup_rows[!entrez[lookup_rows]]
    if (length(lookup_rows)) {
      local <- orgDbEntrez(unique(query[lookup_rows]), org, ignore_case = FALSE)
      orgdb <- local$provenance
      extra <- merge(data.frame(row = lookup_rows, key = query[lookup_rows]),
                     local$candidates, by.x = "key", by.y = "input_id", sort = FALSE)
      extra$kind <- tolower(extra$keytype)
      extra$source <- rep(orgdb$package, nrow(extra))
      extra$record <- extra$entrezid
      extra$priority <- ifelse(extra$keytype == "ENSEMBL", 1L, 5L)
      candidates <- dplyr::distinct(rbind(candidates, extra[columns]))
    }
  }
  provenance <- list(reference_md5 = reference$snapshot$checksum,
                     reference_version = version, orgdb = orgdb)
  if (!is.null(release)) provenance$annotation_version <- release
  if (!is.null(history) && nrow(history) > 0L) provenance$history <- history
  provenance$symbol_conflicts <- symbol_conflicts
  if (alias_policy != "prioritize") provenance$alias_policy <- alias_policy
  blocked <- integer()
  if (symbol_conflicts == "crosscheck" && org %in% c("hsapiens", "mmusculus")) {
    eligible <- which(candidates$row %in% which(!supplied))
    preferred <- preferredEntrezRows(candidates, eligible, length(id))
    conflicts <- symbolEntrezCrossReferenceConflicts(candidates[preferred, , drop = FALSE],
                                                      query, ref, org)
    provenance$symbol_cross_reference_conflicts <- conflicts
    blocked <- conflicts$row
  }
  if (!any(supplied)) {
    result <- selectEntrezEvidence(id, valid, candidates, unique_only, keep_na, provenance,
                                   blocked = blocked, target = target, proteins = proteins, summaries = summaries)
    attr(result, "mapping_audit")$status$symbol_source_conflict <- input_rows %in% disagrees
    return(result)
  }

  is_anchor <- candidates$row > length(id)
  candidates$row[is_anchor] <- anchor_rows[candidates$row[is_anchor] - length(id)]
  candidates$lookup_role <- ifelse(is_anchor, "ensembl_id", "input_id")
  permitted <- is_anchor | !supplied[candidates$row]
  result <- selectEntrezEvidence(id, union(intersect(valid, input_rows), which(supplied)),
                                 candidates, unique_only, keep_na, provenance, permitted, blocked,
                                 target = target, proteins = proteins, summaries = summaries)
  audit <- attr(result, "mapping_audit")
  audit$status$ensembl_id <- ensembl_id
  audit$status$symbol_source_conflict <- input_rows %in% disagrees
  audit$status$status[supplied & !valid_anchor] <- "invalid_ensembl"
  audit$status$status[supplied & audit$status$status == "unmatched"] <- "unresolved_ensembl"
  audit$status$symbol_check <- rep(NA_character_, length(id))
  audit$status$symbol_check[supplied] <- "unavailable"

  symbol_rows <- which(!is_anchor & valid_anchor[candidates$row])
  symbol_best <- preferredEntrezRows(candidates, symbol_rows, length(id))
  symbol_targets <- knownEntrezTargets(candidates, symbol_best)
  anchor_best <- which(is_anchor & audit$candidates$preferred)
  anchor_targets <- knownEntrezTargets(candidates, anchor_best)

  # One key per row and numeric Entrez target preserves the identity of a
  # candidate even when the same symbol or target recurs on other input rows.
  common <- paste(symbol_targets$row, symbol_targets$entrezid, sep = ":") %in%
    paste(anchor_targets$row, anchor_targets$entrezid, sep = ":")
  shared <- tabulate(symbol_targets$row[common], nbins = length(id))
  n_symbol <- tabulate(symbol_targets$row, nbins = length(id))
  n_anchor <- tabulate(anchor_targets$row, nbins = length(id))
  comparable <- n_symbol > 0L & n_anchor > 0L
  compatible <- comparable & shared > 0L
  same <- compatible & shared == n_symbol & shared == n_anchor
  audit$status$symbol_check[comparable] <- "conflict"
  audit$status$symbol_check[compatible] <- "partial_overlap"
  audit$status$symbol_check[same] <- "consistent"
  attr(result, "mapping_audit") <- audit
  result
}

# Check exact nomenclature names with a single stable gene cross-reference.
symbolEntrezCrossReferenceConflicts <- function(preferred, query, ref, org) {
  authority <- if (org == "hsapiens") "HGNC" else "MGI"
  exact_names <- preferred[preferred$source == authority &
                       preferred$kind %in% c("symbol", "previous", "alias") &
                       preferred$key == query[preferred$row] & !is.na(preferred$entrezid),
                     c("row", "key", "source", "record", "entrezid"), drop = FALSE]
  stable <- ref[ref$kind == "ensembl", c("key", "source", "record", "entrezid")]
  links <- dplyr::distinct(stable[stable$source == authority, c("record", "key", "entrezid")])
  # Exclude records with multiple Ensembl gene IDs and Ensembl IDs shared by
  # multiple records in the nomenclature authority.
  shared_key <- duplicated(links$key) | duplicated(links$key, fromLast = TRUE)
  shared_record <- duplicated(links$record) | duplicated(links$record, fromLast = TRUE)
  links <- links[!(shared_key | shared_record) & isOrgDbEnsemblGene(links$key, org), ]
  names(links)[names(links) == "key"] <- "ensembl_id"
  ncbi <- dplyr::distinct(stable[stable$source == "NCBI", c("key", "entrezid")])
  unresolved <- duplicated(ncbi$key) | duplicated(ncbi$key, fromLast = TRUE) | is.na(ncbi$entrezid)
  ncbi <- ncbi[!unresolved, ]
  sourced <- merge(exact_names, links, by = c("record", "entrezid"), sort = FALSE)
  sourced$ncbi_entrezid <- ncbi$entrezid[match(sourced$ensembl_id, ncbi$key)]
  conflicts <- sourced[!is.na(sourced$ncbi_entrezid) & sourced$entrezid != sourced$ncbi_entrezid, ]
  dplyr::distinct(conflicts[c("row", "key", "source", "record", "entrezid", "ensembl_id",
                              "ncbi_entrezid")])
}

preferredEntrezRows <- function(candidates, rows, row_count) {
  ordered <- rows[order(candidates$priority[rows], method = "radix")]
  first <- ordered[!duplicated(candidates$row[ordered])]
  priority <- rep(NA_integer_, row_count)
  priority[candidates$row[first]] <- candidates$priority[first]
  rows[candidates$priority[rows] == priority[candidates$row[rows]]]
}

knownEntrezTargets <- function(candidates, rows) {
  dplyr::distinct(candidates[rows[!is.na(candidates$entrezid[rows])],
                    c("row", "entrezid"), drop = FALSE])
}

selectEntrezEvidence <- function(id, valid, candidates, unique_only, keep_na, provenance,
                                 permitted = rep(TRUE, nrow(candidates)), blocked = integer(),
                                 target = "entrezid", proteins = NULL, summaries = NULL) {
  n <- length(id)
  preferred <- preferredEntrezRows(candidates, which(permitted), n)
  known <- !is.na(candidates$entrezid[preferred])
  targets <- knownEntrezTargets(candidates, preferred)
  counts <- tabulate(targets$row, nbins = n)
  missing <- candidates$row[preferred[!known]]

  status <- rep("missing_input", n)
  status[valid] <- "unmatched"
  status[counts == 1L] <- "matched"
  status[counts > 1L] <- "ambiguous"
  status[missing] <- "missing_target"
  if (unique_only) {
    blocked <- blocked[status[blocked] == "matched"]
    status[blocked] <- "conflicting_cross_reference"
  }

  candidates$preferred <- rep(FALSE, nrow(candidates))
  candidates$preferred[preferred] <- TRUE
  candidates$selected <- rep(FALSE, nrow(candidates))
  selected <- known & (!unique_only | status[candidates$row[preferred]] == "matched")
  candidates$selected[preferred[selected]] <- TRUE
  mapped <- targets[!unique_only | status[targets$row] == "matched", , drop = FALSE]
  if (target == "uniprot") {
    names(proteins)[names(proteins) == "key"] <- "uniprot"
    mapped <- merge(mapped, proteins, by = "entrezid", sort = FALSE)
    if (is.null(summaries)) {
      mapped <- dplyr::distinct(mapped[c("row", "uniprot")])
    } else {
      mapped$summary <- summaries(mapped$entrezid)
      mapped <- collapseMappedSummary(mapped, c("row", "uniprot"))
    }
    by_row <- tabulate(mapped$row, nbins = n)
    status[status == "matched" & by_row == 0L] <- "unmatched"
    status[by_row > 1L] <- "ambiguous"
    if (unique_only) mapped <- mapped[by_row[mapped$row] == 1L, , drop = FALSE]
  }
  if (!is.null(summaries) && target == "entrezid") mapped$summary <- summaries(mapped$entrezid)
  if (keep_na) {
    missing <- setdiff(seq_along(id), mapped$row)
    blank <- data.frame(row = missing, value = rep(NA_character_, length(missing)))
    names(blank)[2L] <- target
    if (!is.null(summaries)) blank$summary <- rep(NA_character_, nrow(blank))
    mapped <- rbind(mapped, blank)
  }
  mapped <- mapped[order(mapped$row), , drop = FALSE]
  result <- data.frame(input_id = id[mapped$row])
  result[[target]] <- mapped[[target]]
  if (!is.null(summaries)) result$summary <- mapped$summary
  candidates$input_id <- id[candidates$row]
  attr(result, "mapping_audit") <- c(list(
    status = data.frame(row = seq_along(id), input_id = id, status = status),
    candidates = candidates), provenance)
  result
}

# Resolve only numeric IDs without an active match. Do not infer a successor
# from the discontinued symbol or project newer changes onto an older release.
geneHistory <- local({
  cached <- NULL
  function(org) {
    if (is.null(cached)) {
      file <- system.file("extdata", "gene-history.tsv.gz", package = "genekitr",
                          mustWork = TRUE)
      data <- utils::read.delim(file, colClasses = "character")
      cached <<- split(data, data$organism)
    }
    cached[[org]]
  }
})

replacedGeneIds <- function(query, rows, ref, org, date) {
  h <- geneHistory(org)
  h <- h[match(query[rows], h$old), , drop = FALSE]
  h$row <- rows
  h <- h[which(!is.na(h$current) & h$date <= gsub("-", "", date, fixed = TRUE)), ]
  if (nrow(h)) {
    active <- ref$entrezid[ref$kind == "entrezid" & ref$key == ref$entrezid]
    h <- h[h$current %in% active, , drop = FALSE]
  }
  rownames(h) <- NULL
  h
}
