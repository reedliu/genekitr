contextWorkbook <- function(x) {
  sheets <- list(evidence = x$evidence, mapping = x$mapping, problems = x$problems)
  tables <- list()
  sources <- list()
  genes <- x$genes %||% stats::setNames(list(x), x$gene_id)

  add_table <- function(name, value, gene) {
    if (!is.data.frame(value)) return(invisible(NULL))
    value <- data.frame(context_gene = rep(gene, nrow(value)), value, check.names = FALSE)
    tables[[name]] <<- c(tables[[name]], list(value))
  }
  add_source <- function(gene, section, info) {
    scalars <- vapply(info, function(value) is.atomic(value) && length(value) == 1L,
                      logical(1L))
    if (!any(scalars)) return(invisible(NULL))
    sources[[length(sources) + 1L]] <<- data.frame(
      gene = gene, section = section, field = names(info)[scalars],
      value = vapply(info[scalars], as.character, character(1L)))
  }

  provenance <- attr(x, "provenance")
  add_source(NA_character_, "Genekitr", list(version = as.character(utils::packageVersion("genekitr")),
                                            organism = provenance$organism))
  add_source(NA_character_, "Gene annotation", provenance$annotation)
  add_source(NA_character_, "Gene annotation", list(message = attr(x$mapping, "annotation_error")))
  for (gene in names(genes)) {
    result <- genes[[gene]]
    for (name in c("coverage", "rows", "candidates", "pathways", "variants", "protein", "sources")) {
      add_table(name, result[[name]], gene)
      add_source(gene, name, attr(result[[name]], "provenance"))
    }
    for (name in names(result$regulatory)) {
      add_table(paste0("contact_", name), result$regulatory[[name]], gene)
    }
    add_source(gene, "Chromatin contact", attr(result$regulatory, "provenance"))
    for (name in names(result$atlas)) {
      atlas <- result$atlas[[name]]
      add_table(paste0("rna_", name), atlas$data, gene)
      add_table(paste0("rna_", name, "_summary"), atlas$summary, gene)
      add_source(gene, name, atlas)
    }
    for (name in c("papers", "summary", "trend")) {
      add_table(paste0("literature_", name), result$literature[[name]], gene)
    }
    add_source(gene, "PubMed", result$literature$query)
  }
  sheets <- c(sheets, lapply(tables, dplyr::bind_rows),
              list(source_details = dplyr::bind_rows(sources)))
  Filter(is.data.frame, sheets)
}

excelSheetNames <- function(names) {
  names <- gsub("[\\[\\]:*?/\\\\]", "_", names, perl = TRUE)
  names <- sub("^'+|'+$", "_", names)
  resolved <- character(length(names))
  for (i in seq_along(names)) {
    label <- substr(names[i], 1L, 31L)
    index <- 1L
    while (tolower(label) %in% tolower(resolved[seq_len(i - 1L)])) {
      index <- index + 1L
      suffix <- paste0("_", index)
      label <- paste0(substr(names[i], 1L, 31L - nchar(suffix)), suffix)
    }
    resolved[i] <- label
  }
  resolved
}
