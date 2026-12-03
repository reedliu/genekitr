#' Find PubMed papers on a gene or topic
#'
#' Search by gene and keywords or ask a question in English or Chinese. Use the hit
#' counts and article records to review the literature for a disease or model.
#' @param term Query terms such as gene IDs or pathways. Use \code{question} for
#'   a natural-language search instead.
#' @param add_term Context phrases to match together, or a named list of
#'   phrase vectors for separate fields in evidence mode.
#' @param num Maximum rows in \code{papers} per query. Defaults to 100.
#'   Annual counts and Excel export use all matches.
#' @param evidence Return a summary of search hits with article-level evidence.
#' @param aliases Optional verified aliases for a single gene in evidence mode.
#' @param publication_type Optional PubMed publication types to include
#'   in evidence mode, for example \code{"review"} or \code{"clinical trial"}.
#' @param journal_issn Optional journal ISSNs for a user-defined journal set.
#' @param sort Article ordering. Use relevance, PubMed Central citation counts
#'   (\code{"cited"}), or date. For queries exceeding PubMed's retrieval limit,
#'   relevance and date keep the order of the leading 9,999 matching records.
#' @param trend Return annual counts and a ggplot trend in evidence mode.
#' @param progress Show a search progress bar and status messages. Defaults to
#'   TRUE in interactive R sessions.
#' @param excel Optional path to a new XLSX file containing all matching
#'   records. Unfinished downloads resume when rerun with the same arguments
#'   and path.
#' @param expand Expand selected gene names and context phrases with
#'   reviewed synonyms and MeSH terms. Set to FALSE for literal matching.
#' @param question Optional Chinese or English literature question with one or more
#'   gene symbols and search topics. Set up the local model with
#'   \code{setModel()} before using natural language.
#' @param previous Optional \code{interpretation} from an earlier result to refine
#'   with \code{question}.
#' @return A named list with one entry per term or gene. A basic search returns article
#'   data frames. Evidence mode returns \code{papers} (article records), \code{summary}
#'   (hit counts) and \code{query} (the search string). \code{trend} and \code{plot}
#'   describe annual hits across all matches. \code{excel} is the path to the full
#'   export when requested.
#' @details Each context concept must match. Supported synonyms and MeSH
#'   terms can match within a concept. \code{summary} counts gene-only hits,
#'   context hits and hits after any publication and journal filters.
#'   Search counts describe literature volume. Use the abstracts to assess
#'   relevance. Citation counts come from PubMed Central.
#'
#'   \code{trend}, \code{excel} and named contexts enable evidence mode.
#'   Named contexts have their own results in \code{contexts}. A natural-language
#'   search includes \code{interpretation} so you can check the translated concepts
#'   or pass them to \code{previous}. If interpretation fails, keyword guidance
#'   is printed and the call returns \code{NULL} invisibly.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#getpubmed}{Online function guide}
#' @export
#' @examples
#' \donttest{
#' x <- getPubmed("TP53", "glioblastoma", num = 10, trend = TRUE)
#' x$TP53$papers
#' x$TP53$plot
#' }
#' \dontrun{
#' # Run setModel() first for a question in natural language.
#' question <- "Find original studies on BRCA1 in pancreatic cancer"
#' x <- getPubmed(question = question, num = 10)
#' x$BRCA1$query
#' }
getPubmed <- function(term = NULL, add_term = NULL, num = 100, evidence = FALSE,
                       aliases = NULL, publication_type = NULL, journal_issn = NULL,
                       sort = c("relevance", "cited", "date"),
                       trend = FALSE, excel = NULL, progress = interactive(),
                       expand = TRUE, question = NULL, previous = NULL) {
  if (!is.logical(evidence) || length(evidence) != 1L || is.na(evidence)) {
    stop("'evidence' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(trend) || length(trend) != 1L || is.na(trend)) {
    stop("'trend' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(progress) || length(progress) != 1L || is.na(progress)) {
    stop("'progress' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.logical(expand) || length(expand) != 1L || is.na(expand)) {
    stop("'expand' must be TRUE or FALSE.", call. = FALSE)
  }
  interpretation <- NULL
  if (!is.null(question)) {
    if (!is.null(term) || !is.null(add_term)) {
      stop("Use 'question' or 'term' and 'add_term' to specify the search.", call. = FALSE)
    }
    interpretation <- pubmedQuestionPlan(question, previous, progress)
    if (is.null(interpretation)) return(invisible(NULL))
    term <- interpretation$gene
    if (length(interpretation$notes)) {
      message("Review interpretation$notes for conditions the local model could not express.")
    }
  } else if (!is.null(previous)) {
    stop("'previous' requires a new 'question'.", call. = FALSE)
  }
  result <- pubmedEvidence(term, add_term, num, aliases, publication_type,
                           journal_issn, match.arg(sort), trend, excel, progress, expand,
                           interpretation)
  if (!is.null(interpretation) || evidence || trend || !is.null(excel) || is.list(add_term)) {
    return(result)
  }

  # Preserve the familiar column names for callers using the original table mode.
  lapply(result, function(entry) {
    papers <- entry$papers
    fields <- c(authors = "authorString", journal = "journalTitle", year = "pubYear",
                publication_type = "pubType", cited_by = "citedByCount",
                abstract = "abstractText")
    names(papers)[match(names(fields), names(papers))] <- unname(fields)
    attr(papers, "hit_count") <- entry$summary$filtered_hits
    attr(papers, "provenance") <- entry$provenance
    papers
  })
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
