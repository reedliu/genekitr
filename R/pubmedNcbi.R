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

pubmedNcbiSearch <- function(query, sort = "relevance", limit = 0L) {
  response <- pubmedNcbiRequest(
    "esearch", c(term = query, sort = if (sort == "date") "pub date" else "relevance",
                 retmax = min(limit, 9999L))
  )
  search <- response$esearchresult
  count <- suppressWarnings(as.numeric(search$count))
  if (length(count) != 1L || !is.finite(count) || count < 0 || count != trunc(count) ||
      length(search$errorlist)) {
    stop("NCBI PubMed could not complete the search.", call. = FALSE)
  }
  ids <- as.character(unlist(search$idlist, use.names = FALSE))
  if (length(ids) != min(limit, 9999L, count) || anyNA(ids) || anyDuplicated(ids) ||
      !all(grepl("^[0-9]+$", ids))) {
    stop("NCBI PubMed returned an incomplete PMID list.", call. = FALSE)
  }
  list(count = count, ids = ids, query = search$querytranslation)
}

pubmedNcbiComplete <- function(query, sort, search, report) {
  if (search$count <= 9999L) return(search)
  report("Collecting all matching PMIDs in batches.")
  collect <- function(first, last) {
    term <- sprintf("(%s) AND %.0f:%.0f[UID]", query, first, last)
    batch <- pubmedNcbiSearch(term, sort, limit = 9999L)
    if (batch$count <= 9999L) return(batch$ids)
    if (first >= last) stop("NCBI PubMed could not divide the PMID range.", call. = FALSE)
    middle <- floor((first + last) / 2)
    c(collect(first, middle), collect(middle + 1, last))
  }
  # Preserve the server's leading result order. UID ranges supply the tail
  # beyond the first 9,999 matches exposed by PubMed ESearch.
  full <- collect(1, 999999999)
  if (length(full) != search$count || anyDuplicated(full) || !all(search$ids %in% full)) {
    stop("NCBI PubMed's result set changed during the search. Please retry.", call. = FALSE)
  }
  search$ids <- c(search$ids, setdiff(full, search$ids))
  search
}

pubmedNcbiBatches <- function(ids, size, cache, endpoint, fetch, report) {
  batches <- split(ids, (seq_along(ids) - 1L) %/% size)
  done <- 0L
  result <- lapply(batches, function(batch) {
    data <- pubmedCache(cache, list(endpoint, batch), function() {
      block <- tryCatch(fetch(batch), error = function(error) {
        Sys.sleep(1)
        fetch(batch)
      })
      if (nrow(block) != length(batch) || anyDuplicated(block$pmid) ||
          !setequal(block$pmid, batch)) {
        stop("NCBI PubMed returned an incomplete batch of ", endpoint, " records.",
             call. = FALSE)
      }
      block[match(batch, block$pmid), , drop = FALSE]
    })
    done <<- done + length(batch)
    if (length(batches) > 1L) report(done, " / ", length(ids), " ", endpoint, " records.")
    data
  })
  dplyr::bind_rows(result)
}

pubmedNcbiSummaries <- function(ids, cache, report) {
  if (!length(ids)) {
    return(data.frame(pmid = character(), year = integer(), cited_by = integer()))
  }
  pubmedNcbiBatches(ids, 200L, cache, "summary", function(batch) {
    results <- pubmedNcbiRequest("esummary", c(id = paste(batch, collapse = ",")))$result
    rows <- lapply(as.character(unlist(results$uids, use.names = FALSE)), function(id) {
      record <- results[[id]]
      date <- record$pubdate
      if (is.null(date) || is.na(date) || !nzchar(date)) date <- record$epubdate
      data.frame(pmid = id, year = suppressWarnings(as.integer(substr(
                   if (length(date)) date else NA_character_, 1L, 4L
                 ))),
                 cited_by = suppressWarnings(as.integer(
                   if (length(record$pmcrefcount)) record$pmcrefcount else NA_character_
                 )))
    })
    dplyr::bind_rows(rows)
  }, report)
}

pubmedNcbiPapers <- function(ids, cache, report) {
  if (!length(ids)) {
    return(data.frame(pmid = character(), title = character(), authors = character(),
                      journal = character(), year = integer(), doi = character(),
                      publication_type = character(), cited_by = integer(),
                      abstract = character(), url = character()))
  }
  get_text <- function(node, path) xml2::xml_text(xml2::xml_find_first(node, path))
  get_list <- function(node, path) {
    values <- xml2::xml_text(xml2::xml_find_all(node, path))
    if (length(values)) paste(values, collapse = " | ") else NA_character_
  }
  article_row <- function(record) {
    id <- get_text(record, "./MedlineCitation/PMID | ./BookDocument/PMID")
    data.frame(
      pmid = id, title = get_text(record, ".//ArticleTitle | .//BookTitle"),
      authors = get_list(record, ".//AuthorList/Author/LastName"),
      journal = get_text(record, ".//Article/Journal/Title | .//BookTitle"),
      year = suppressWarnings(as.integer(substr(get_text(record,
        ".//PubDate/*[self::Year or self::MedlineDate] | .//ArticleDate/Year"), 1L, 4L))),
      doi = get_text(record, ".//ArticleId[@IdType='doi']"),
      publication_type = get_list(record, ".//PublicationType"),
      cited_by = NA_integer_,
      abstract = get_list(record, ".//Abstract/AbstractText"),
      url = paste0("https://pubmed.ncbi.nlm.nih.gov/", id, "/")
    )
  }
  pubmedNcbiBatches(ids, 100L, cache, "article", function(batch) {
    response <- pubmedNcbiRequest("efetch", c(id = paste(batch, collapse = ",")), xml = TRUE)
    records <- xml2::xml_find_all(response, "/PubmedArticleSet/*[self::PubmedArticle or self::PubmedBookArticle]")
    dplyr::bind_rows(lapply(records, article_row))
  }, report)
}
