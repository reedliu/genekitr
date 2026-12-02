pubmedEvidence <- function(term, add_term, num, aliases, publication_type,
                           journal_issn, sort, trend, excel, progress, expand, interpretation = NULL) {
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
    label_terms <- add_term
    if (!is.null(interpretation)) {
      label_terms <- vapply(interpretation$concepts, paste, character(1L), collapse = " / ")
    }
    label <- if (length(label_terms)) paste(label_terms, collapse = " + ") else "All fields"
    contexts <- stats::setNames(list(add_term), label)
  }
  cache <- if (!is.null(excel)) {
    key <- digest::digest(list("NCBI PubMed", excel, term, contexts, aliases,
                               publication_type, journal_issn, sort), algo = "sha256")
    file.path(dirname(excel), paste0(".genekitr-pubmed-", key))
  }
  count_cache <- new.env(parent = emptyenv())
  clause <- function(values, field, collapse) {
    if (length(values)) paste0("(", paste0('"', values, '"[', field, ']',
                                           collapse = collapse), ")")
  }
  filter <- c(clause(publication_type, "Publication Type", " OR "),
              clause(journal_issn, "ISSN", " OR "))
  excluded <- if (isTRUE(interpretation$exclude_reviews)) {
    paste("NOT", clause(c("Review", "Meta-Analysis"), "Publication Type", " OR "))
  }

  analyze <- function(gene, context, label) {
    gene_names <- unique(c(gene, aliases, if (expand) pubmedGeneAliases(gene)))
    gene_query <- clause(gene_names, "Title/Abstract", " OR ")
    groups <- if (is.null(interpretation)) as.list(context) else interpretation$concepts
    context_terms <- vapply(groups, function(group) {
      alternatives <- unique(vapply(group, pubmedContextClause, character(1L), expand = expand))
      if (length(alternatives) == 1L) return(alternatives)
      paste0("(", paste(alternatives, collapse = " OR "), ")")
    }, character(1L))
    context_query <- paste(c(gene_query, context_terms), collapse = " AND ")
    filtered_query <- paste(c(paste(c(context_query, filter), collapse = " AND "), excluded),
                            collapse = " ")
    report <- function(...) {
      if (progress) message("PubMed [", gene, " / ", label, "] ", ...)
    }
    report("Searching NCBI PubMed.")
    started <- proc.time()[["elapsed"]]
    complete <- trend || !is.null(excel) || sort == "cited"
    search <- pubmedCache(cache, list("search", filtered_query, sort), function() {
      result <- pubmedNcbiSearch(filtered_query, sort, if (complete) 9999L else num)
      if (complete) result <- pubmedNcbiComplete(filtered_query, sort, result, report)
      result
    })
    all_summaries <- trend || sort == "cited"
    article_count <- if (is.null(excel)) min(num, length(search$ids)) else length(search$ids)
    summary_count <- if (all_summaries) length(search$ids) else article_count
    queries <- c(context = context_query, gene = gene_query)
    assign(filtered_query, search$count, envir = count_cache)
    count_queries <- unique(queries[!vapply(queries, exists, logical(1L),
                                            envir = count_cache, inherits = FALSE)])
    total <- article_count + summary_count + length(count_queries)
    bar <- if (progress && total > 0L) utils::txtProgressBar(max = total, style = 3, width = 30)
    on.exit(if (!is.null(bar)) close(bar))
    completed <- 0L
    advance <- function(n) {
      if (!is.null(bar)) {
        completed <<- completed + n
        utils::setTxtProgressBar(bar, completed)
        utils::flush.console()
      }
    }

    summaries <- if (all_summaries) pubmedNcbiSummaries(search$ids, cache, advance)
    ids <- search$ids
    if (sort == "cited") ids <- summaries$pmid[order(-summaries$cited_by, na.last = TRUE)]
    if (is.null(excel)) ids <- utils::head(ids, num)
    papers <- pubmedNcbiPapers(ids, cache, advance)
    if (is.null(summaries)) summaries <- pubmedNcbiSummaries(ids, cache, advance)
    index <- match(papers$pmid, summaries$pmid)
    papers$year <- summaries$year[index]
    papers$cited_by <- summaries$cited_by[index]

    totals <- c(filtered = search$count)
    errors <- list()
    for (scope in names(queries)) {
      query <- queries[[scope]]
      totals[[scope]] <- tryCatch({
        if (!exists(query, envir = count_cache, inherits = FALSE)) {
          assign(query, pubmedNcbiSearch(query)$count, envir = count_cache)
        }
        get(query, envir = count_cache, inherits = FALSE)
      }, error = function(e) {
        errors[[scope]] <<- conditionMessage(e)
        NA_real_
      })
      if (query %in% count_queries) {
        advance(1L)
        count_queries <- setdiff(count_queries, query)
      }
    }
    if (!is.null(bar)) {
      close(bar)
      bar <- NULL
    }

    output <- list(
      summary = data.frame(gene = gene, gene_hits = totals[["gene"]],
                           context_hits = totals[["context"]], filtered_hits = search$count,
                           returned = nrow(papers)),
      papers = papers, count_errors = errors,
      query = c(gene = gene_query, context = context_query, filtered = filtered_query),
      provenance = list(source = "NCBI PubMed E-utilities",
                        annual_year = "Publication date, then electronic date if missing",
                        citation_metric = "Citations from PubMed Central (ESummary pmcrefcount)",
                        retrieved = format(Sys.time(), tz = "UTC", usetz = TRUE), sort = sort,
                        source_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/")
    )
    if (!is.null(interpretation)) output$interpretation <- interpretation
    if (trend) output$trend <- pubmedAnnualCounts(summaries$year, label)
    report("Finished in ", round(proc.time()[["elapsed"]] - started, 1), " s.")
    output
  }

  result <- lapply(term, function(gene) {
    analyses <- Map(analyze, gene = gene, context = contexts, label = names(contexts))
    names(analyses) <- names(contexts)
    result <- if (is.list(add_term)) list(contexts = analyses) else analyses[[1L]]
    if (!is.list(add_term)) result$context <- names(analyses)[1L]
    if (trend && is.list(add_term)) result$trend <- do.call(rbind, lapply(analyses, "[[", "trend"))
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

pubmedGeneAliases <- function(gene) {
  # NCBI Gene 20750 (mouse Spp1) and MGI:98389.
  if (tolower(gene) == "spp1") c("osteopontin", "secreted phosphoprotein 1")
}

pubmedContextClause <- function(phrase, expand) {
  literal <- paste0('"', phrase, '"[Title/Abstract]')
  if (!expand) return(literal)
  key <- tolower(phrase)
  alternatives <- if (key %in% c("mouse", "mice", "murine", "mus musculus")) {
    c('"mouse"[Title/Abstract]', '"mice"[Title/Abstract]', '"murine"[Title/Abstract]',
      '"Mus musculus"[Title/Abstract]', '"Mice"[MeSH Terms]')
  } else if (key == "brain") {
    c(literal, '"cerebral"[Title/Abstract]', '"Brain"[MeSH Terms]')
  } else if (key == "myelin formation") {
    c(literal, '"myelination"[Title/Abstract]')
  } else if (key == "myelin") {
    c("myelin*[Title/Abstract]", "remyelin*[Title/Abstract]",
      "demyelin*[Title/Abstract]", '"Myelin Sheath"[MeSH Terms]')
  } else if (key == "disease") {
    c("diseas*[Title/Abstract]", '"Disease"[MeSH Terms]', '"Disease Models, Animal"[MeSH Terms]')
  }
  if (length(alternatives)) return(paste0("(", paste(alternatives, collapse = " OR "), ")"))
  literal
}
