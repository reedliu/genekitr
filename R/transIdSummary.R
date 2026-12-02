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
  geneTextByEntrez(info$entrezid, summary, ids)
}

geneNamesByEntrez <- function(info, ids) {
  geneTextByEntrez(info$entrezid, annotationText(info, "gene_name"), ids)
}

geneTextByEntrez <- function(entrez, text, ids) {
  known <- !is.na(text) & nzchar(trimws(text)) & !is.na(entrez)
  pairs <- unique(data.frame(entrezid = as.character(entrez[known]), text = text[known]))
  pairs <- pairs[!duplicated(pairs$entrezid) & !duplicated(pairs$entrezid, fromLast = TRUE), ]
  pairs$text[match(ids, pairs$entrezid)]
}

annotationText <- function(info, field) {
  if (!field %in% names(info)) return(rep(NA_character_, nrow(info)))
  as.character(info[[field]])
}

legacySummaryTable <- function(org, hgVersion, include_names = FALSE) {
  empty <- data.frame(entrezid = character(), summary = character())
  has_summaries <- org %in% c("hsapiens", "mmusculus")
  if (!has_summaries && !include_names) return(empty)
  if (has_summaries) message("RefSeq summaries are sourced from the legacy Genekitr gene annotation.")
  tryCatch(ensAnno(org, hgVersion = hgVersion, version_note = TRUE), error = function(e) {
    message("Could not load the legacy gene annotations. ", conditionMessage(e))
    empty
  })
}

collapseMappedSummary <- function(mapped, keys, summary_columns = "summary") {
  if (length(summary_columns) > 1L && "gene_name" %in% summary_columns) {
    # Resolve name and summary conflicts independently for the same output ID.
    names <- collapseMappedSummary(mapped, keys, "gene_name")
    summaries <- collapseMappedSummary(mapped, keys, setdiff(summary_columns, "gene_name"))
    return(dplyr::left_join(summaries, names, by = keys))
  }
  mapped <- unique(mapped[c(keys, summary_columns)])
  shared <- duplicated(mapped[keys]) | duplicated(mapped[keys], fromLast = TRUE)
  mapped[shared, summary_columns] <- NA_character_
  unique(mapped)
}
