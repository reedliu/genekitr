exprSingleCell <- function(ids) {
  path <- exprArchive("cell")
  connection <- unz(path, "rna_single_cell_type.tsv", open = "r")
  on.exit(close(connection))
  if (!identical(readLines(connection, n = 1L), "Gene\tGene name\tCell type\tnCPM")) {
    stop("The HPA single-cell expression fields have changed.", call. = FALSE)
  }

  keys <- unique(exprGeneKey(ids))
  keys <- keys[!is.na(keys) & nzchar(keys)]
  wants_ensembl <- any(grepl("^ENSG[0-9]+$", keys))
  pattern <- NULL
  if (length(keys) <= 32L && all(grepl("^[A-Z0-9_.-]+$", keys))) {
    literals <- paste0("\\Q", keys, "\\E", collapse = "|")
    pattern <- paste0("^(?:[^\t]*\t)?(?:", literals, ")\t")
  }
  records <- list()
  repeat {
    lines <- readLines(connection, n = 32768L)
    if (!length(lines)) break
    if (!is.null(pattern)) {
      keep <- grep(pattern, lines, perl = TRUE, ignore.case = TRUE, useBytes = TRUE)
    } else {
      first_tab <- regexpr("\t", lines, fixed = TRUE)
      remainder <- substring(lines, first_tab + 1L)
      second_tab <- regexpr("\t", remainder, fixed = TRUE)
      symbols <- toupper(substr(remainder, 1L, second_tab - 1L))
      matched <- symbols %in% keys
      if (wants_ensembl) matched <- matched | substr(lines, 1L, first_tab - 1L) %in% keys
      keep <- which(matched)
    }
    if (length(keep)) records[[length(records) + 1L]] <- lines[keep]
  }
  if (!length(records)) return(NULL)

  table <- utils::read.delim(text = unlist(records, use.names = FALSE),
                             header = FALSE, quote = "", comment.char = "",
                             col.names = c("ensembl", "symbol", "cell_type", "nCPM"))
  hits <- exprMatches(ids, table$ensembl, table$symbol)
  dplyr::bind_rows(lapply(which(lengths(hits) > 0L), function(i) {
    rows <- hits[[i]]
    exprRows(i, ids[i], table$symbol[rows], table$cell_type[rows],
             table$nCPM[rows], "nCPM", statistic = "source_value")
  }))
}
