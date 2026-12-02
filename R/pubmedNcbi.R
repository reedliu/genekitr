pubmedNcbiRequest <- local({
  last_request <- -Inf
  function(endpoint, query, xml = FALSE) {
    url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/", endpoint, ".fcgi")
    parameters <- c(db = "pubmed", tool = "genekitr",
                    retmode = if (xml) "xml" else "json", query)
    now <- proc.time()[["elapsed"]]
    delay <- 0.35 - (now - last_request)
    if (delay > 0) Sys.sleep(delay)
    last_request <<- proc.time()[["elapsed"]]
    if (!xml) return(contextJson(url, parameters, timeout = 12))
    response <- curl::curl_fetch_memory(contextQueryURL(url, parameters),
                                        handle = curl::new_handle(connecttimeout = 5, timeout = 12))
    if (response$status_code != 200L) {
      stop("NCBI PubMed returned HTTP ", response$status_code, ".", call. = FALSE)
    }
    xml2::read_xml(response$content, options = "NONET")
  }
})

pubmedNcbiSearch <- function(query, sort = "relevance", history = FALSE) {
  search <- pubmedNcbiRequest(
    "esearch", c(term = query, sort = if (sort == "date") "pub date" else "relevance",
                 retmax = if (history) 9999 else 0, usehistory = if (history) "y" else "n")
  )$esearchresult
  count <- suppressWarnings(as.numeric(search$count))
  if (length(count) != 1L || !is.finite(count) || count < 0 || count != trunc(count)) {
    stop("NCBI PubMed did not return a valid search count.", call. = FALSE)
  }
  search$count <- count
  search
}

pubmedNcbiYears <- function(search) {
  ids <- as.character(unlist(search$idlist, use.names = FALSE))
  if (length(ids) != search$count || anyNA(ids) || anyDuplicated(ids)) {
    stop("NCBI PubMed could not list all matching IDs.", call. = FALSE)
  }
  if (!length(ids)) return(integer())
  if (!all(grepl("^[0-9]+$", ids))) {
    stop("NCBI PubMed returned invalid PMIDs.", call. = FALSE)
  }
  history <- c(query_key = search$querykey, WebEnv = search$webenv)
  if (length(history) != 2L) stop("NCBI PubMed did not return search history.", call. = FALSE)
  size <- 200L
  pages <- lapply(seq.int(0, length(ids) - 1L, by = size), function(offset) {
    response <- pubmedNcbiRequest("esummary", c(history, retstart = offset, retmax = size))$result
    returned <- as.character(unlist(response$uids, use.names = FALSE))
    expected <- ids[seq.int(offset + 1L, min(offset + size, length(ids)))]
    if (length(returned) != length(expected) || !setequal(returned, expected)) {
      stop("NCBI PubMed returned an incomplete annual summary.", call. = FALSE)
    }
    vapply(expected, function(id) {
      record <- response[[id]]
      date <- record$pubdate
      if (is.null(date) || !nzchar(date)) date <- record$epubdate
      if (is.null(date)) return(NA_character_)
      substr(date, 1L, 4L)
    }, character(1L))
  })
  unlist(pages, use.names = FALSE)
}

pubmedNcbiPreview <- function(ids) {
  if (!length(ids)) return(pubmedRecords(NULL))
  batches <- split(ids, (seq_along(ids) - 1L) %/% 200L)
  records <- lapply(batches, function(batch) {
    articles <- pubmedNcbiRequest("efetch", c(id = paste(batch, collapse = ",")), xml = TRUE)
    xml2::xml_find_all(articles, "/PubmedArticleSet/PubmedArticle")
  })
  get_text <- function(node, path) xml2::xml_text(xml2::xml_find_first(node, path))
  get_list <- function(node, path) {
    values <- xml2::xml_text(xml2::xml_find_all(node, path))
    if (length(values)) paste(values, collapse = " | ") else NA_character_
  }
  article_row <- function(record) {
    data.frame(
      pmid = get_text(record, "./MedlineCitation/PMID"),
      title = get_text(record, ".//ArticleTitle"),
      authorString = get_list(record, ".//Article/AuthorList/Author/LastName"),
      journalTitle = get_text(record, ".//Article/Journal/Title"),
      pubYear = substr(get_text(record, ".//JournalIssue/PubDate/*[self::Year or self::MedlineDate]"), 1L, 4L),
      doi = get_text(record, ".//ArticleId[@IdType='doi']"),
      pubType = get_list(record, ".//PublicationTypeList/PublicationType"),
      abstractText = get_list(record, "./MedlineCitation/Article/Abstract/AbstractText")
    )
  }
  rows <- lapply(records, function(batch) dplyr::bind_rows(lapply(batch, article_row)))
  papers <- pubmedRecords(dplyr::bind_rows(rows))
  papers[match(ids[ids %in% papers$pmid], papers$pmid), , drop = FALSE]
}

pubmedNcbiTrend <- function(gene, aliases, context, label, publication_type, journal_issn,
                            sort, num, count_cache) {
  clause <- function(values, field, collapse) {
    if (length(values)) paste0("(", paste0('"', values, '"[', field, ']',
                                           collapse = collapse), ")")
  }
  gene_query <- clause(unique(c(gene, aliases)), "Title/Abstract", " OR ")
  context_query <- paste(c(gene_query, clause(context, "Title/Abstract", " AND ")),
                         collapse = " AND ")
  filtered_query <- paste(c(context_query, clause(publication_type, "Publication Type", " OR "),
                            clause(journal_issn, "ISSN", " OR ")), collapse = " AND ")
  search <- pubmedNcbiSearch(filtered_query, sort, history = TRUE)
  if (search$count > 9999) stop("NCBI PubMed annual summaries support up to 9,999 hits.",
                                call. = FALSE)
  years <- pubmedNcbiYears(search)
  ids <- utils::head(as.character(unlist(search$idlist, use.names = FALSE)), num)
  errors <- list()
  papers <- tryCatch(pubmedNcbiPreview(ids), error = function(e) {
    errors$preview <<- conditionMessage(e)
    pubmedRecords(NULL)
  })
  if (nrow(papers) < length(ids) && is.null(errors$preview)) {
    errors$preview <- "NCBI did not provide article metadata for every preview PMID."
  }
  totals <- c(filtered = search$count)
  assign(filtered_query, search$count, envir = count_cache)
  queries <- c(context = context_query, gene = gene_query)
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
  }
  list(
    summary = data.frame(gene = gene, gene_hits = totals[["gene"]],
                         context_hits = totals[["context"]], filtered_hits = totals[["filtered"]],
                         returned = nrow(papers)),
    papers = papers, count_errors = errors,
    query = c(gene = gene_query, context = context_query, filtered = filtered_query),
    provenance = list(source = "NCBI PubMed E-utilities",
                      annual_year = "PubMed publication date, then electronic date if missing",
                      retrieved = format(Sys.time(), tz = "UTC", usetz = TRUE), sort = sort,
                      source_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"),
    trend = pubmedAnnualCounts(years, label)
  )
}
