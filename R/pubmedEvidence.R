pubmedEvidence <- function(term, add_term, num, aliases, publication_type,
                           journal_issn, sort, trend, excel, progress) {
  phrases <- function(x, argument, optional = TRUE) {
    if (is.null(x) && optional) return(character())
    if (!is.character(x) || !length(x) || anyNA(x) || any(!nzchar(trimws(x))) ||
        any(grepl("[[:cntrl:]\"\\\\]", x))) {
      stop("Supply plain search phrases for '", argument, "'.", call. = FALSE)
    }
    unique(trimws(x))
  }
  term <- phrases(term, "term", optional = FALSE)
  contexts <- NULL
  if (is.list(add_term)) {
    labels <- names(add_term)
    if (!length(add_term) || is.null(labels) || anyNA(labels) ||
        any(!nzchar(trimws(labels))) || anyDuplicated(labels)) {
      stop("Supply a named list of distinct context labels.", call. = FALSE)
    }
    contexts <- lapply(add_term, phrases, argument = "add_term", optional = FALSE)
  } else {
    add_term <- phrases(add_term, "add_term")
  }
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
  if (!is.null(excel)) excel <- pubmedExcelPath(excel)
  if (is.null(contexts)) {
    label <- if (length(add_term)) paste(add_term, collapse = " + ") else "All fields"
    contexts <- stats::setNames(list(add_term), label)
  }
  quoted <- function(field, values) paste0(field, ':"', values, '"')
  group_filter <- function(field, values) {
    if (length(values)) paste0("(", paste(quoted(field, values), collapse = " OR "), ")")
  }
  filters <- c(group_filter("PUB_TYPE", publication_type), group_filter("ISSN", journal_issn))
  cache <- if (!is.null(excel)) {
    key <- digest::digest(list(excel, term, contexts, aliases, filters, sort), algo = "sha256")
    file.path(dirname(excel), paste0(".genekitr-pubmed-", key))
  }
  count_cache <- new.env(parent = emptyenv())
  ncbi_counts <- new.env(parent = emptyenv())
  analyze <- function(gene, context, label) {
    gene_query <- paste("SRC:MED AND", group_filter("TITLE_ABS", unique(c(gene, aliases))))
    context_query <- paste(c(gene_query, if (length(context)) quoted("TITLE_ABS", context)),
                           collapse = " AND ")
    filtered_query <- paste(c(context_query, filters), collapse = " AND ")
    started <- proc.time()[["elapsed"]]
    report <- function(...) {
      if (progress) message("PubMed [", gene, " / ", label, "] ", ...)
    }
    if (is.null(excel) && trend && sort != "cited") {
      report("Searching NCBI PubMed.")
      fast <- tryCatch(pubmedNcbiTrend(gene, aliases, context, label, publication_type,
                                       journal_issn, sort, num, ncbi_counts), error = identity)
      if (!inherits(fast, "error")) {
        if (length(fast$count_errors)) report("Some supplementary results are unavailable. See 'count_errors'.")
        report("Finished in ", round(proc.time()[["elapsed"]] - started, 1), " s.")
        return(fast)
      }
      report("NCBI PubMed could not complete the trend. Using Europe PMC.")
    }
    initial <- list()
    if (is.null(excel) && trend) {
      if (sort == "cited") report("Fetching the article preview and annual counts from Europe PMC.")
      requests <- list(
        preview = list(query = filtered_query, size = num, type = "core", sort = sort),
        annual = list(query = filtered_query, size = 1000L, cursor = "*")
      )
      for (query in unique(c(context_query, gene_query))) {
        if (query != filtered_query && !exists(query, envir = count_cache, inherits = FALSE)) {
          requests[[query]] <- list(query = query)
        }
      }
      initial <- pubmedInitialPages(requests)
      matched <- initial$preview
      if (inherits(matched, "error")) stop(matched)
      papers <- pubmedRecords(matched$resultList$result)
    } else if (is.null(excel)) {
      report("Fetching article preview.")
      matched <- pubmedSearchPage(filtered_query, size = num, type = "core", sort = sort)
      papers <- pubmedRecords(matched$resultList$result)
    } else {
      report("Downloading the complete article list.")
      matched <- pubmedAllPages(filtered_query, type = "core", sort = sort, cache = cache,
                                progress = report)
      papers <- matched$papers
    }
    counts <- c(filtered = matched$hitCount)
    errors <- list()
    for (scope in c("context", "gene")) {
      query <- if (scope == "context") context_query else gene_query
      previous <- if (scope == "context") "filtered" else "context"
      preceding_query <- if (scope == "context") filtered_query else context_query
      counts[[scope]] <- counts[[previous]]
      if (!identical(query, preceding_query)) {
        counts[[scope]] <- tryCatch({
          if (!exists(query, envir = count_cache, inherits = FALSE)) {
            count_page <- initial[[query]]
            if (inherits(count_page, "error")) stop(count_page)
            if (is.null(count_page)) count_page <- pubmedSearchPage(query)
            assign(query, count_page$hitCount, envir = count_cache)
          }
          get(query, envir = count_cache, inherits = FALSE)
        }, error = function(e) {
          errors[[scope]] <<- conditionMessage(e)
          NA_real_
        })
      }
    }
    result <- list(
      summary = data.frame(gene = gene, gene_hits = counts[["gene"]],
                           context_hits = counts[["context"]],
                           filtered_hits = counts[["filtered"]], returned = nrow(papers)),
      papers = papers, count_errors = errors,
      query = c(gene = gene_query, context = context_query, filtered = filtered_query),
      provenance = list(source = "PubMed via Europe PMC", api_version = matched$version,
                        retrieved = format(Sys.time(), tz = "UTC", usetz = TRUE),
                        sort = sort, source_url = pubmedSearchURL())
    )
    if (trend) {
      annual <- tryCatch({
        years <- papers$year
        if (nrow(papers) != matched$hitCount) {
          first <- initial$annual
          if (inherits(first, "error")) stop(first)
          years <- pubmedAllPages(filtered_query, type = "lite", first = first,
                                  progress = report)$papers$year
        }
        pubmedAnnualCounts(years, label)
      }, error = function(e) {
        result$trend_error <<- conditionMessage(e)
        NULL
      })
      result["trend"] <- list(annual)
    }
    if (length(errors)) report("Some supplementary counts are unavailable. See 'count_errors'.")
    if (!is.null(result$trend_error)) report("Annual counts are unavailable. See 'trend_error'.")
    report("Finished in ", round(proc.time()[["elapsed"]] - started, 1), " s.")
    result
  }

  result <- lapply(term, function(gene) {
    analyses <- Map(function(context, label) analyze(gene, context, label),
                    contexts, names(contexts))
    names(analyses) <- names(contexts)
    result <- if (is.list(add_term)) list(contexts = analyses) else analyses[[1L]]
    if (!is.list(add_term)) result$context <- names(analyses)[1L]
    if (trend && is.list(add_term)) {
      providers <- lapply(analyses, function(entry) entry$provenance$source)
      result$trend <- do.call(rbind, lapply(names(analyses), function(name) {
        annual <- analyses[[name]][["trend"]]
        if (!is.null(annual) && nrow(annual) && length(unique(providers)) > 1L) {
          annual$source <- rep(providers[[name]], nrow(annual))
        }
        annual
      }))
    }
    if (trend) result["plot"] <- list(pubmedTrendPlot(result[["trend"]], gene))
    result
  })
  names(result) <- term
  if (!is.null(excel)) {
    if (progress) message("PubMed is writing the Excel workbook.")
    pubmedWriteExcel(result, excel)
    if (dir.exists(cache)) {
      unlink(list.files(cache, pattern = "^[0-9a-f]{64}\\.rds$", full.names = TRUE))
      if (!length(list.files(cache, all.files = TRUE, no.. = TRUE))) unlink(cache, recursive = TRUE)
    }
    result <- lapply(result, function(x) {
      x$excel <- excel
      x
    })
  }
  result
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
