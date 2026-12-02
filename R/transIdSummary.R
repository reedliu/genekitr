refseqSummary <- function(info) {
  if (!"summary" %in% names(info)) return(rep(NA_character_, nrow(info)))
  summary <- as.character(info$summary)
  summary[!grepl("\\[provided by (NCBI )?RefSeq[ ,\\]]", summary,
                 ignore.case = TRUE, perl = TRUE)] <- NA_character_
  summary
}

refseqSummaryByEntrez <- function(info, ids, curated = FALSE) {
  if (!length(ids) || all(is.na(ids)) || !"entrezid" %in% names(info)) {
    return(rep(NA_character_, length(ids)))
  }
  summary <- if (curated) info$summary else refseqSummary(info)
  known <- !is.na(summary) & !is.na(info$entrezid)
  pairs <- unique(data.frame(entrezid = as.character(info$entrezid[known]), summary = summary[known]))
  pairs <- pairs[!duplicated(pairs$entrezid) & !duplicated(pairs$entrezid, fromLast = TRUE), ]
  pairs$summary[match(ids, pairs$entrezid)]
}

legacySummaryTable <- function(org, hgVersion) {
  empty <- data.frame(entrezid = character(), summary = character())
  if (!org %in% c("hsapiens", "mmusculus")) return(empty)
  message("RefSeq summaries are sourced from the legacy Genekitr gene annotation.")
  tryCatch(ensAnno(org, hgVersion = hgVersion, version_note = TRUE), error = function(e) {
    message("Could not load the legacy RefSeq summaries: ", conditionMessage(e))
    empty
  })
}

collapseMappedSummary <- function(mapped, keys, summary_columns = "summary") {
  mapped <- unique(mapped[c(keys, summary_columns)])
  shared <- duplicated(mapped[keys]) | duplicated(mapped[keys], fromLast = TRUE)
  mapped[shared, summary_columns] <- NA_character_
  unique(mapped)
}
