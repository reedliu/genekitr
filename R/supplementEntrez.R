entrezEnsemblPrefixes <- c(hsapiens = "ENSG", mmusculus = "ENSMUSG",
                           rnorvegicus = "ENSRNOG", drerio = "ENSDARG")

isOrgDbEnsemblGene <- function(ids, org) {
  prefix <- entrezEnsemblPrefixes[[org]]
  grepl(paste0("^", prefix, "[0-9]+(\\.[0-9]+)?$"), toupper(trimws(ids)))
}

# Build a local OrgDb lookup for the requested namespace, expanding all targets
# before applying the caller's uniqueness policy.
orgDbEntrez <- function(ids, org, ignore_case = TRUE) {
  package <- if (org == "mmusculus") "org.Mm.eg.db" else "org.Hs.eg.db"
  if (!requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace(package, quietly = TRUE)) {
    stop("Install AnnotationDbi and ", package, " with BiocManager to use OrgDb fallback.",
         call. = FALSE)
  }
  db <- getExportedValue(package, package)
  normalize <- function(x, type) {
    x <- trimws(x)
    if (ignore_case || type == "ENSEMBL") x <- toupper(x)
    if (type == "ENSEMBL") x <- sub("\\.[0-9]+$", "", x)
    x
  }
  lookup <- function(inputs, type) {
    empty <- data.frame(input_id = character(), entrezid = character(),
                        keytype = character(), stringsAsFactors = FALSE)
    if (!length(inputs)) return(empty)
    keys <- AnnotationDbi::keys(db, keytype = type)
    normalized_keys <- normalize(keys, type)
    normalized_inputs <- normalize(inputs, type)
    matching_keys <- keys[normalized_keys %in% normalized_inputs]
    if (!length(matching_keys)) return(empty)
    found <- suppressMessages(AnnotationDbi::select(db, keys = matching_keys,
                                                   columns = "ENTREZID", keytype = type))
    pairs <- data.frame(query_key = normalize(found[[type]], type),
                        entrezid = as.character(found$ENTREZID))
    pairs <- unique(pairs[grepl("^[0-9]+$", pairs$entrezid), , drop = FALSE])
    if (!nrow(pairs)) return(empty)
    result <- merge(data.frame(input_id = inputs, query_key = normalized_inputs),
                    pairs, by = "query_key", sort = FALSE)
    result$keytype <- type
    result[c("input_id", "entrezid", "keytype")]
  }

  ensembl <- isOrgDbEnsemblGene(ids, org)
  gene_ids <- lookup(ids[ensembl], "ENSEMBL")
  symbols <- lookup(ids[!ensembl], "SYMBOL")
  aliases <- lookup(setdiff(ids[!ensembl], symbols$input_id), "ALIAS")
  list(candidates = rbind(gene_ids, symbols, aliases),
       provenance = list(package = package,
                         version = as.character(utils::packageVersion(package)),
                         metadata = AnnotationDbi::metadata(db)))
}

supplementEntrez <- function(original_id, primary_keys, primary, unique_only, keep_na, org) {
  inputs <- unique(data.frame(input_id = original_id, primary_key = primary_keys,
                              stringsAsFactors = FALSE))
  valid <- !is.na(inputs$input_id) & nzchar(trimws(inputs$input_id))
  primary <- data.frame(primary_key = replace_greek(as.character(primary$input_id)),
                        entrezid = as.character(primary$entrezid))
  primary <- primary[grepl("^[0-9]+$", primary$entrezid) &
                       !is.na(primary$primary_key), , drop = FALSE]
  primary_hits <- merge(inputs[valid, , drop = FALSE], primary, by = "primary_key",
                        sort = FALSE)
  evidence <- unique(primary_hits[c("input_id", "entrezid")])
  evidence$keytype <- rep(NA_character_, nrow(evidence))
  evidence$source <- rep("Genekitr", nrow(evidence))
  evidence$selected <- rep(TRUE, nrow(evidence))
  status <- data.frame(input_id = inputs$input_id, status = rep("unmatched", nrow(inputs)),
                       stringsAsFactors = FALSE)
  status$status[!valid] <- "missing_input"
  status$status[valid & status$input_id %in% evidence$input_id] <- "genekitr"
  unresolved <- status$input_id[status$status == "unmatched"]

  orgdb <- NULL
  if (length(unresolved)) {
    supplemental <- orgDbEntrez(unresolved, org)
    orgdb <- supplemental$provenance
    candidates <- unique(supplemental$candidates)
    # One namespace is selected per input. Count distinct Entrez targets.
    counts <- table(candidates$input_id)
    tied <- names(counts)[counts > 1L]
    candidates$source <- rep(orgdb$package, nrow(candidates))
    candidates$selected <- !unique_only | !candidates$input_id %in% tied
    status$status[status$input_id %in% candidates$input_id] <- "orgdb"
    status$status[status$input_id %in% tied] <- "ambiguous_orgdb"
    evidence <- rbind(evidence, candidates)
  }
  result <- evidence[evidence$selected, c("input_id", "entrezid"), drop = FALSE]
  if (keep_na) {
    missing <- status$input_id[!status$input_id %in% result$input_id]
    result <- rbind(result, data.frame(input_id = missing,
                                       entrezid = rep(NA_character_, length(missing))))
  }
  result <- result[order(match(result$input_id, inputs$input_id)), , drop = FALSE]
  rownames(result) <- NULL
  attr(result, "mapping_audit") <- list(status = status, candidates = evidence,
                                        orgdb = orgdb)
  result
}
