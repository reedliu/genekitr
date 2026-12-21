exprFetalURL <- function(file) {
  paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/GSE156793/suppl/GSE156793_",
         file, ".txt.gz")
}

exprFetal <- function(ids, tissue) {
  genes <- utils::read.csv(exprArchive("fetal_genes"), check.names = FALSE)
  if (!all(c("gene_id", "gene_short_name") %in% names(genes))) {
    stop("The fetal atlas gene annotation fields have changed.", call. = FALSE)
  }
  hits <- exprMatches(ids, genes$gene_id, genes$gene_short_name)
  matched <- which(lengths(hits) == 1L)
  if (!length(matched)) return(NULL)
  selected <- unique(genes$gene_id[unlist(hits[matched], use.names = FALSE)])
  expression <- exprFetalMatrix(exprArchive("fetal"), selected)
  groups <- names(expression)[-1L]
  organs <- sub("-.*$", "", groups)
  if (anyDuplicated(groups) || any(!grepl("^[^-]+-.+$", groups))) {
    stop("The fetal atlas organ and cell-type labels have changed.", call. = FALSE)
  }
  if (!is.null(tissue)) {
    scope <- tryCatch(biosampleMatch(tissue, organs, "fetal organ", "listBiosamples(source = 'fetal')"),
      error = function(e) stop(conditionMessage(e), "\nAvailable fetal organs: ",
                               toString(sort(unique(organs))), ".", call. = FALSE))
    groups <- groups[organs %in% scope]
  }
  detection <- exprFetalMatrix(exprArchive("fetal_detection"), selected)
  if (!setequal(names(expression), names(detection)) || anyDuplicated(names(detection))) {
    stop("The fetal expression and detection files list different cell groups.", call. = FALSE)
  }
  if (!setequal(expression$RowID, detection$RowID)) {
    stop("The fetal expression and detection files list different genes.", call. = FALSE)
  }

  dplyr::bind_rows(lapply(matched, function(i) {
    gene <- genes[hits[[i]], ]
    values <- as.numeric(expression[match(gene$gene_id, expression$RowID), groups])
    fraction <- as.numeric(detection[match(gene$gene_id, detection$RowID), groups])
    if (any(fraction < 0 | fraction > 1, na.rm = TRUE)) {
      stop("The fetal detection file contains proportions outside 0\u20131.", call. = FALSE)
    }
    measured <- is.finite(values)
    rows <- exprRows(i, ids[i], gene$gene_short_name, sub("^[^-]+-", "", groups[measured]),
                     values[measured])
    rows$tissue <- sub("-.*$", "", groups[measured])
    rows$detected_fraction <- fraction[measured]
    rows
  }))
}

exprFetalMatrix <- function(path, gene_ids) {
  connection <- gzfile(path, open = "rt")
  on.exit(close(connection))
  header <- readLines(connection, n = 1L)
  if (length(header) != 1L || !startsWith(header, "RowID,")) {
    stop("The fetal atlas matrix fields have changed.", call. = FALSE)
  }
  kept <- list()
  repeat {
    lines <- readLines(connection, n = 1024L)
    if (!length(lines)) break
    id <- substr(lines, 1L, regexpr(",", lines, fixed = TRUE) - 1L)
    selected <- lines[id %in% gene_ids]
    if (length(selected)) kept[[length(kept) + 1L]] <- selected
  }
  table <- utils::read.csv(text = c(header, unlist(kept, use.names = FALSE)), check.names = FALSE)
  if (anyDuplicated(table$RowID)) stop("Duplicate gene rows in the fetal atlas.", call. = FALSE)
  table
}
