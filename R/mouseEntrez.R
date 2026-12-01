# Convert mouse identifiers using the versioned MGI cross-reference and the
# cached Genekitr annotation. Keep original spellings and candidate evidence.
mouseEntrez <- function(id, reference_path, annotation, unique_only, keep_na,
                        use_orgdb) {
  if (!is.character(reference_path) || length(reference_path) != 1L ||
      is.na(reference_path) || !file.exists(reference_path)) {
    stop("Supply a readable mouse reference TSV or TSV.GZ.", call. = FALSE)
  }
  reference <- utils::read.delim(reference_path, colClasses = "character",
                                 na.strings = "", check.names = FALSE)
  required <- c("key", "entrezid", "kind", "mgi_id")
  if (!identical(names(reference), required) || !nrow(reference) ||
      anyNA(reference[c("key", "kind", "mgi_id")]) ||
      any(!nzchar(trimws(reference$key))) ||
      any(!reference$kind %in% c("ensembl", "symbol", "alias", "previous")) ||
      any(!grepl("^MGI:[0-9]+$", reference$mgi_id)) ||
      any(!is.na(reference$entrezid) & !grepl("^[0-9]+$", reference$entrezid)) ||
      any(reference$kind == "ensembl" & !grepl("^ENSMUSG[0-9]+$", reference$key))) {
    stop("Invalid mouse reference. Use benchmarks/build_mouse_reference.py.", call. = FALSE)
  }
  checksum <- unname(tools::md5sum(reference_path))
  version <- annotationReferenceVersion(reference_path, checksum)
  reportAnnotationVersion("MGI mouse reference", version)
  id <- as.character(id)
  query <- trimws(id)
  valid <- which(!is.na(query) & nzchar(query))
  stable <- isOrgDbEnsemblGene(query, "mmusculus")
  numeric <- grepl("^[0-9]+$", query)
  query[stable] <- sub("\\.[0-9]+$", "", toupper(query[stable]))
  reference$token <- tolower(reference$key)
  hits <- merge(data.frame(row = valid, token = tolower(query[valid])),
                reference, by = "token", sort = FALSE)
  exact <- hits$key == query[hits$row]
  stable_hit <- hits$kind == "ensembl"
  # MGI can record retired Ensembl identifiers as withdrawn names or aliases.
  historical_id <- stable[hits$row] & exact & hits$kind %in% c("previous", "alias")
  keep <- stable[hits$row] == stable_hit | historical_id
  hits$priority <- ifelse(exact & hits$kind %in% c("symbol", "ensembl"), 1L,
                          ifelse(exact, 2L, 4L))
  hits <- hits[keep, , drop = FALSE]
  hits$source <- rep("MGI", nrow(hits))
  candidates <- hits[c("row", "key", "entrezid", "kind", "mgi_id", "source", "priority")]

  fields <- intersect(c("symbol", "entrezid", "ensembl", "ncbi_alias", "ensembl_alias"),
                      names(annotation))
  local <- unique(annotation[grepl("^[0-9]+$", annotation$entrezid), fields, drop = FALSE])
  local$gene_id <- as.character(local$entrezid)
  cached <- auditId(query, local, policy = "all")$candidates
  rows <- cached$input_row_id
  keep <- (cached$match_type == "exact_ensembl") == stable[rows] &
    (cached$match_type != "exact_entrezid" | numeric[rows])
  cached <- cached[keep, , drop = FALSE]
  rows <- cached$input_row_id
  cache_candidates <- data.frame(
    row = rows, key = cached$matched_value, entrezid = cached$candidate_gene_id,
    kind = cached$match_type, mgi_id = rep(NA_character_, length(rows)),
    source = rep("Genekitr", length(rows)),
    priority = ifelse(stable[rows] | cached$match_type == "exact_entrezid", 1L,
                      ifelse(cached$matched_value == query[rows], 3L, 4L))
  )
  candidates <- unique(rbind(candidates, cache_candidates))

  orgdb <- NULL
  unresolved <- setdiff(valid, candidates$row)
  if (use_orgdb && length(unresolved)) {
    result <- orgDbEntrez(unique(query[unresolved]), "mmusculus")
    orgdb <- result$provenance
    fallback <- merge(data.frame(row = unresolved, key = query[unresolved]),
                      result$candidates, by.x = "key", by.y = "input_id", sort = FALSE)
    if (nrow(fallback)) {
      candidates <- rbind(candidates, data.frame(
        row = fallback$row, key = fallback$key, entrezid = fallback$entrezid,
        kind = fallback$keytype, mgi_id = NA_character_, source = orgdb$package,
        priority = 5L
      ))
    }
  }
  selectEntrezEvidence(id, valid, candidates, unique_only, keep_na,
                       list(mouse_reference_md5 = checksum, reference_version = version,
                            orgdb = orgdb))
}
