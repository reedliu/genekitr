contextMapGenes <- function(ids, fit, links, variants, protein, org) {
  known <- unique(c(links$gene, variants$gene, protein$gene,
                    sub("^(expression|cna)_", "", grep("^(expression|cna)_", names(variants), value = TRUE))))
  known <- known[!is.na(known) & nzchar(known)]
  mapping <- data.frame(input_id = ids, gene = rep(NA_character_, length(ids)),
                        status = "missing_input", candidates = NA_character_)
  valid <- !is.na(ids) & nzchar(ids)
  if (!is.null(fit)) {
    mapping$gene[valid] <- ids[valid]
    mapping$status[valid] <- "input_namespace"
    return(mapping)
  }
  for (i in which(valid)) {
    matches <- if (ids[i] %in% known) ids[i] else known[tolower(known) == tolower(ids[i])]
    if (length(matches) == 1L) {
      mapping$gene[i] <- matches
      mapping$status[i] <- "source_match"
    } else if (length(matches) > 1L) {
      mapping$status[i] <- "ambiguous"
      mapping$candidates[i] <- paste(sort(matches), collapse = " | ")
    } else {
      mapping$status[i] <- "unmatched"
    }
  }
  pending <- which(mapping$status == "unmatched")
  terms <- transIdTerms(ids[pending], NULL)
  if (!is.null(terms)) {
    term_rows <- pending[terms$source != "gene"]
    mapping$status[term_rows] <- "non_gene_id"
    pending <- setdiff(pending, term_rows)
  }
  if (!length(pending)) return(mapping)
  keys <- unique(ids[pending])
  resolved <- tryCatch(
    transId(keys, "symbol", org = org, keepNA = TRUE, symbol_conflicts = "abstain",
            alias_policy = "nomenclature"),
    error = function(e) e)
  if (inherits(resolved, "error")) {
    mapping$status[pending] <- "reference_unavailable"
    attr(mapping, "annotation_error") <- conditionMessage(resolved)
    return(mapping)
  }
  audit <- attr(resolved, "mapping_audit")
  for (i in pending) {
    symbols <- unique(resolved$symbol[which(resolved$input_id == ids[i] & !is.na(resolved$symbol) &
                                             nzchar(resolved$symbol))])
    status <- audit$status$status[match(ids[i], keys)]
    if (length(symbols) > 1L || any(status %in% c("ambiguous", "conflicting_cross_reference"))) {
      mapping$status[i] <- "ambiguous"
      if (length(symbols)) mapping$candidates[i] <- paste(sort(symbols), collapse = " | ")
    } else if (length(symbols) == 1L) {
      mapping$gene[i] <- symbols
      mapping$status[i] <- "annotation_match"
    }
  }
  attr(mapping, "annotation_version") <- attr(resolved, "annotation_version")
  mapping
}
