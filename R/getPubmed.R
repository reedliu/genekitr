#' Get 'PubMed' paper records by searching abstract
#'
#' PubMed<https://pubmed.ncbi.nlm.nih.gov/> is a free search engine accessing primarily the database of references
#' and abstracts on life ciences and biomedical topics.
#'
#' @param term query terms e.g. gene id, GO/KEGG pathway
#' @param add_term Context phrases to match together, or a named list of
#'   phrase vectors for separate fields in evidence mode.
#' @param num Maximum records to return per query. Default is 100.
#' @param evidence Return a summary of search hits with article-level evidence.
#' @param aliases Optional verified aliases for a single gene in evidence mode.
#' @param publication_type Optional Europe PMC publication types to include
#'   in evidence mode, for example `"review"` or `"clinical trial"`.
#' @param journal_issn Optional journal ISSNs for a user-defined journal set.
#' @param sort Article ordering in evidence mode. Use relevance, citation
#'   count, or date.
#' @param trend Return annual counts and a ggplot trend in evidence mode.
#' @param progress Show search progress messages in evidence mode. Defaults to
#'   TRUE in interactive R sessions.
#' @param excel Optional path to a new XLSX file containing all matching
#'   records. Unfinished downloads resume when rerun with the same arguments
#'   and path.
#' @importFrom europepmc epmc_search
#' @return A named list of PubMed record tables. With `evidence = TRUE`,
#'   each gene has a summary of hits, the returned papers, exact queries
#'   and retrieval provenance. With `trend = TRUE`, each gene also has
#'   `trend` and `plot` entries. With `excel`, each gene includes the
#'   workbook path. A named list in `add_term` returns evidence for each field
#'   under `contexts`.
#' @details Evidence mode searches PubMed-indexed records. Annual trends with
#'   relevance or date sorting use NCBI PubMed E-utilities when available.
#'   Europe PMC serves citation sorting, full Excel exports and fallback
#'   searches. Each result records its provider and exact query. NCBI records
#'   report citation counts as missing.
#'   Quoted gene and alias phrases are searched in titles and abstracts
#'   together with every supplied context phrase. The summary records the gene
#'   query total, the context query total and the total after the optional
#'   publication type and journal filters. Search hits measure mentions. Article metadata,
#'   abstracts and links support review of relevance and study design.
#'   Annual counts use publication years from all matches under the specified
#'   filters. The workbook contains all matched records and the search queries.
#'   Each of `trend`, `excel` and a named list of contexts enables evidence mode.
#' @export
#' @examples
#' \donttest{
#' term <- c("Tp53", "Brca1", "Tet2")
#' add_term <- c("stem cell", "mouse")
#' l <- getPubmed(term, add_term, num = 30)
#' # very easy to output
#' expoSheet(l, data_name = term, filename = "test.xlsx", dir = tempfile())
#' }
getPubmed <- function(term, add_term = NULL, num = 100, evidence = FALSE,
                       aliases = NULL, publication_type = NULL, journal_issn = NULL,
                       sort = c("relevance", "cited", "date"),
                       trend = FALSE, excel = NULL, progress = interactive()) {
  if (!is.logical(evidence) || length(evidence) != 1L || is.na(evidence)) {
    stop("'evidence' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(trend) || length(trend) != 1L || is.na(trend)) {
    stop("'trend' must be TRUE or FALSE.", call. = FALSE)
  }
  if (evidence || trend || !is.null(excel) || is.list(add_term)) {
    if (!is.logical(progress) || length(progress) != 1L || is.na(progress)) {
      stop("'progress' must be TRUE or FALSE.", call. = FALSE)
    }
    return(pubmedEvidence(term, add_term, num, aliases, publication_type,
                          journal_issn, match.arg(sort), trend, excel, progress))
  }
  if (!is.null(add_term)) {
    supp <- paste0("AND ABSTRACT:", add_term) %>% paste(collapse = " ")
  } else {
    supp <- NULL
  }

  res <- lapply(term, function(i) {
    europepmc::epmc_search(
      query = paste0("ABSTRACT:", i, " ", supp),
      limit = num
    )
  })
  names(res) <- term

  return(res)
}



#--- sub function for plotting ---#
getPubmedTrend <- function(term, add_term = NULL, period) {
  if (!is.null(add_term)) {
    supp <- paste0("AND ABSTRACT:", add_term) %>% paste(collapse = " ")
  } else {
    supp <- NULL
  }

  res <- lapply(term, function(i) {
    europepmc::epmc_hits_trend(paste0("ABSTRACT:", i, " ", supp), period = period, synonym = FALSE)
  })
  names(res) <- term

  return(res)
}


#--- DEPRECATED---#
# genPubmed <- function(id,
#                       keywords,
#                       field = "ALL") {
#   #--- args ---#
#   if (!requireNamespace("easyPubMed", quietly = TRUE)) {
#     stop("Package easyPubMed needed for this function to work. Please install it.",
#       call. = FALSE
#     )
#   }
#
#   stopifnot(
#     is.character(id),
#     is.character(keywords)
#   )
#
#   field <- toupper(field)
#
#   data <- showNCBI("pubmed")
#   if (field %in% data$Name) {
#     message(paste0(
#       "Search example: ",
#       paste0(id[1], " [", field, "] AND ", keywords, " [", field, "] ")
#     ))
#   } else {
#     warning(paste0("Wrong field argument: ", field), "\nUse default: ALL")
#     field <- "ALL"
#   }
#
#
#   #--- code ---#
#   l <- list()
#   l <- sapply(id, function(x) {
#     query <- paste0(x, " [", field, "] AND ", keywords, " [", field, "] ")
#     entrez_id <- easyPubMed::get_pubmed_ids(query)
#     if (entrez_id$Count == "0") {
#       pub_df <- data.frame(title = "NA", date = "NA", doi = "NA", pmid = "NA", journal = "NA")
#       l[[x]] <- pub_df
#     } else {
#       myxml <- easyPubMed::fetch_pubmed_data(pubmed_id_list = entrez_id)
#       pub_df <- suppressMessages(easyPubMed::table_articles_byAuth(
#         pubmed_data = myxml,
#         included_authors = "first",
#         max_chars = 0,
#         encoding = "ASCII"
#       ) %>%
#         tidyr::unite("date", year, month, day) %>%
#         dplyr::select(title, date, doi, pmid, journal))
#
#       l[[x]] <- pub_df
#     }
#     invisible(l)
#   })
#   names(l) <- id
#
#   res <- lapply(seq_len(length(l)), function(n) {
#     l[[n]] %>%
#       dplyr::mutate(gene = rep(names(l)[n], nrow(l[[n]]))) %>%
#       dplyr::relocate(gene, .before = dplyr::everything())
#   }) %>%
#     do.call(rbind, .)
#
#   return(res)
# }
#
#
# showNCBI <- function(db = "pubmed") {
#   # suppress binding notes
#   fields <- rentrez::entrez_db_searchable(db)
#   res <- as.data.frame(fields)[1:3]
#
#   if (nrow(res) == 0) { # nocov start
#     message("Something is wrong in your input,
#             NULL will be returned, please check.")
#     return(NULL)
#   } # nocov end
#   return(res)
# }
#
# utils::globalVariables(c("year","month","day","title","doi","pmid","journal","gene"))
