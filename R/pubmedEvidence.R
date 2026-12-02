pubmedEvidence <- function(term, add_term, num, aliases, publication_type,
                           journal_issn, sort) {
  phrases <- function(x, argument, optional = TRUE) {
    if (is.null(x) && optional) return(character())
    if (!is.character(x) || !length(x) || anyNA(x) || any(!nzchar(trimws(x))) ||
        any(grepl("[[:cntrl:]\"\\\\]", x))) {
      stop("Supply plain search phrases for '", argument, "'.", call. = FALSE)
    }
    unique(trimws(x))
  }
  term <- phrases(term, "term", optional = FALSE)
  add_term <- phrases(add_term, "add_term")
  aliases <- phrases(aliases, "aliases")
  publication_type <- phrases(publication_type, "publication_type")
  journal_issn <- phrases(journal_issn, "journal_issn")
  if (any(!grepl("^[0-9]{4}-[0-9]{3}[0-9X]$", journal_issn))) {
    stop("'journal_issn' must contain ISSNs such as '0028-0836'.", call. = FALSE)
  }
  if (length(aliases) && length(term) != 1L) {
    stop("'aliases' applies to a single gene.", call. = FALSE)
  }
  if (!is.numeric(num) || is.complex(num) || length(num) != 1L ||
      !is.finite(num) || num < 1 || num > 1000 || num != trunc(num)) {
    stop("'num' must be an integer from 1 to 1000 in evidence mode.", call. = FALSE)
  }
  endpoint <- "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
  quoted <- function(field, values) paste0(field, ':"', values, '"')
  search <- function(query, records = FALSE) {
    order <- switch(sort, relevance = NULL, cited = "CITED desc", date = "FIRST_PDATE desc")
    response <- contextJson(
      endpoint, c(query = query, sort = if (records) order,
                  resultType = if (records) "core" else "lite",
                  pageSize = if (records) num else 1, format = "json", synonym = "false")
    )
    if (length(response$hitCount) != 1L || !is.numeric(response$hitCount) ||
        !is.finite(response$hitCount)) {
      stop("Europe PMC did not return a search count.", call. = FALSE)
    }
    response
  }

  result <- lapply(term, function(gene) {
    gene_query <- paste0("SRC:MED AND (",
                         paste(quoted("TITLE_ABS", unique(c(gene, aliases))), collapse = " OR "), ")")
    context_query <- paste(c(gene_query, if (length(add_term)) quoted("TITLE_ABS", add_term)),
                           collapse = " AND ")
    type_filter <- if (length(publication_type)) {
      paste0("(", paste(quoted("PUB_TYPE", publication_type), collapse = " OR "), ")")
    }
    journal_filter <- if (length(journal_issn)) {
      paste0("(", paste(quoted("ISSN", journal_issn), collapse = " OR "), ")")
    }
    filtered_query <- paste(c(context_query, type_filter, journal_filter), collapse = " AND ")

    matched <- search(filtered_query, records = TRUE)
    counts <- c(filtered = matched$hitCount)
    errors <- list()
    for (scope in c("context", "gene")) {
      query <- if (scope == "context") context_query else gene_query
      previous <- if (scope == "context") filtered_query else context_query
      if (identical(query, previous)) {
        counts[[scope]] <- tail(counts, 1L)
      } else {
        counts[[scope]] <- tryCatch(search(query)$hitCount, error = function(e) {
          errors[[scope]] <<- conditionMessage(e)
          NA_real_
        })
      }
    }
    papers <- pubmedRecords(matched$resultList$result)
    list(summary = data.frame(gene = gene, gene_hits = counts[["gene"]],
                              context_hits = counts[["context"]],
                              filtered_hits = counts[["filtered"]], returned = nrow(papers)),
         papers = papers, count_errors = errors,
         query = c(gene = gene_query, context = context_query, filtered = filtered_query),
         provenance = list(source = "PubMed via Europe PMC", api_version = matched$version,
                           retrieved = format(Sys.time(), tz = "UTC", usetz = TRUE),
                           sort = sort, source_url = endpoint))
  })
  stats::setNames(result, term)
}

pubmedRecords <- function(records) {
  if (is.null(records)) records <- data.frame()
  if (!is.data.frame(records)) stop("Europe PMC returned an invalid article table.", call. = FALSE)
  field <- function(name, missing = NA_character_) {
    value <- records[[name]]
    if (is.null(value)) rep(missing, nrow(records)) else value
  }
  journal <- field("journalTitle")
  core_journal <- records$journalInfo$journal$title
  if (!is.null(core_journal)) {
    missing <- is.na(journal) | !nzchar(journal)
    journal[missing] <- core_journal[missing]
  }
  publication_type <- field("pubType")
  types <- records$pubTypeList$pubType
  if (!is.null(types)) {
    missing <- is.na(publication_type) | !nzchar(publication_type)
    publication_type[missing] <- vapply(types[missing], function(values) {
      values <- values[!is.na(values) & nzchar(values)]
      if (length(values)) paste(values, collapse = "; ") else NA_character_
    }, character(1L))
  }
  pmid <- as.character(field("pmid"))
  papers <- data.frame(
    pmid = pmid, title = field("title"), authors = field("authorString"),
    journal = journal, year = field("pubYear"), doi = field("doi"),
    publication_type = publication_type, cited_by = field("citedByCount", NA_integer_),
    abstract = field("abstractText"),
    url = ifelse(is.na(pmid), NA_character_, paste0("https://pubmed.ncbi.nlm.nih.gov/", pmid, "/")),
    stringsAsFactors = FALSE
  )
  papers[is.na(pmid) | !duplicated(pmid), , drop = FALSE]
}
