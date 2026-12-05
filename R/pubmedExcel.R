pubmedExcelPath <- function(excel) {
  if (!is.character(excel) || length(excel) != 1L || is.na(excel) ||
      !grepl("\\.xlsx$", excel, ignore.case = TRUE)) {
    stop("'excel' must be a path ending in .xlsx.", call. = FALSE)
  }
  path <- path.expand(excel)
  parent <- dirname(path)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(normalizePath(parent, winslash = "/", mustWork = TRUE), basename(path))
  if (file.exists(path)) stop("The Excel path already exists. Choose a new path.", call. = FALSE)
  path
}

pubmedWriteExcel <- function(result, excel) {
  groups <- lapply(result, function(gene) {
    if (is.null(gene$contexts)) stats::setNames(list(gene), gene$context) else gene$contexts
  })
  rows <- lapply(names(groups), function(gene) {
    lapply(names(groups[[gene]]), function(label) {
      entry <- groups[[gene]][[label]]
      publication <- entry$papers
      publication$gene <- rep(gene, nrow(publication))
      publication$context <- rep(label, nrow(publication))
      list(papers = publication[c("gene", "context", names(entry$papers))],
           summary = cbind(context = label, entry$summary),
           queries = data.frame(gene = gene, context = label, scope = names(entry$query),
                                query = unname(entry$query), retrieved = entry$provenance$retrieved,
                                source = entry$provenance$source,
                                citation_metric = entry$provenance$citation_metric,
                                api_version = if (is.null(entry$provenance$api_version)) NA_character_ else
                                  entry$provenance$api_version),
           annual = if (!is.null(entry$trend)) {
             cbind(gene = rep(gene, nrow(entry$trend)), entry$trend)
           })
    })
  })
  rows <- do.call(c, rows)
  workbook <- openxlsx::createWorkbook()
  write <- function(name, data) {
    stopifnot(nrow(data) < 1048576L)
    openxlsx::addWorksheet(workbook, name)
    openxlsx::writeDataTable(workbook, name, data, tableStyle = "TableStyleLight9")
    openxlsx::freezePane(workbook, name, firstRow = TRUE)
  }
  write("Summary", dplyr::bind_rows(lapply(rows, "[[", "summary")))
  write("Queries", dplyr::bind_rows(lapply(rows, "[[", "queries")))
  annual <- dplyr::bind_rows(lapply(rows, "[[", "annual"))
  if (nrow(annual)) write("Annual", annual)
  papers <- dplyr::bind_rows(lapply(rows, "[[", "papers"))
  # Excel cells store up to 32,767 characters.
  papers$abstract <- substr(papers$abstract, 1L, 32767L)
  if (!nrow(papers)) {
    openxlsx::addWorksheet(workbook, "Papers")
    openxlsx::writeData(workbook, "Papers", papers)
  } else {
    blocks <- split(seq_len(nrow(papers)), (seq_len(nrow(papers)) - 1L) %/% 1048575L)
    for (i in seq_along(blocks)) {
      sheet <- if (i == 1L) "Papers" else paste0("Papers_", i)
      write(sheet, papers[blocks[[i]], , drop = FALSE])
      openxlsx::setColWidths(workbook, sheet, cols = which(names(papers) %in%
                               c("title", "abstract", "url")), widths = 56)
    }
  }
  temporary <- tempfile(".pubmed-", tmpdir = dirname(excel), fileext = ".xlsx")
  on.exit(unlink(temporary))
  openxlsx::saveWorkbook(workbook, temporary, overwrite = TRUE)
  if (file.exists(excel) || !file.rename(temporary, excel)) {
    stop("Could not publish the completed PubMed workbook to 'excel'.", call. = FALSE)
  }
}
