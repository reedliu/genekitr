#' Import a g:Profiler enrichment report
#'
#' Read a g:Profiler report for \code{plotEnrich()}.
#' @param x Result from \code{gprofiler2::gost()}, a table of g:GOSt results, or a path
#'   to a g:GOSt CSV, TSV or API JSON report.
#' @return A data frame with the original adjusted P value in \code{p.adjust}, the
#'   matched count, term and effective domain sizes, and available intersections.
#'   The \code{enrichment_provenance} attribute includes the supplied report metadata.
#'   For a multi-query report, subset the \code{query} column before plotting.
#' @details \code{p.adjust} inherits the source correction, such as g:SCS or FDR.
#'   Fold enrichment uses the query size and effective domain reported for each
#'   term. An ordered query can use different query sizes across terms.
#' @seealso \code{plotEnrich()}, \code{asEnrich()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/import-and-plot.html#importgprofiler}{Online function guide}
#' @export
importGProfiler <- function(x) {
  file <- NULL
  if (is.character(x) && length(x) == 1L && !is.na(x) && file.exists(x)) {
    file <- x
    x <- switch(tolower(tools::file_ext(file)),
                json = jsonlite::fromJSON(file, simplifyVector = FALSE),
                csv = utils::read.csv(file, check.names = FALSE),
                tsv = utils::read.delim(file, check.names = FALSE),
                stop("Use a CSV, TSV or JSON g:Profiler report.", call. = FALSE))
  }
  metadata <- NULL
  if (is.list(x) && !is.data.frame(x)) {
    metadata <- x$meta
    x <- x$result
    if (is.list(x) && !is.data.frame(x)) {
      x <- dplyr::bind_rows(lapply(x, function(row) {
        row$parents <- list(row$parents)
        row$intersections <- list(row$intersections)
        row
      }))
    }
  }
  if (!is.data.frame(x) || !nrow(x)) stop("Supply a nonempty g:Profiler result.", call. = FALSE)
  # Web exports can use spaced headers. Normalize only documented fields.
  names(x) <- gsub("[ .-]+", "_", tolower(trimws(names(x))))
  aliases <- c(native = "term_id", name = "term_name", adjusted_p_value = "p_value",
               term_size_in_background = "term_size")
  for (from in names(aliases)) {
    if (from %in% names(x) && !aliases[[from]] %in% names(x)) {
      names(x)[names(x) == from] <- aliases[[from]]
    }
  }
  required <- c("term_id", "term_name", "source", "p_value", "intersection_size",
                "query_size", "term_size", "effective_domain_size")
  if (anyDuplicated(names(x))) stop("Duplicate g:Profiler columns after normalization.", call. = FALSE)
  if (!all(required %in% names(x))) {
    stop("Required g:Profiler columns: ", paste(setdiff(required, names(x)), collapse = ", "),
         ". For multiple queries, export a separate result row per query and term.", call. = FALSE)
  }
  number <- function(field) {
    value <- x[[field]]
    if (!is.numeric(value)) value <- suppressWarnings(as.numeric(as.character(value)))
    if (any(!is.finite(value) | value < 0)) stop("Invalid g:Profiler field: ", field, ".", call. = FALSE)
    value
  }
  p <- number("p_value")
  count <- number("intersection_size")
  query_size <- number("query_size")
  term_size <- number("term_size")
  domain <- number("effective_domain_size")
  if (any(p > 1 | query_size == 0 | term_size == 0 | domain == 0 |
          count > pmin(query_size, term_size) | term_size > domain | query_size > domain)) {
    stop("The g:Profiler probabilities or set sizes are inconsistent.", call. = FALSE)
  }
  result <- data.frame(ID = as.character(x$term_id), Description = as.character(x$term_name),
                       source = as.character(x$source), p.adjust = p, Count = count,
                       GeneRatio = count / query_size, RichFactor = count / term_size,
                       FoldEnrich = (count / query_size) / (term_size / domain),
                       query_size = query_size, term_size = term_size, effective_domain_size = domain)
  if ("query" %in% names(x)) result$query <- as.character(x$query)
  if ("significant" %in% names(x)) result$significant <- x$significant
  if ("intersection" %in% names(x)) {
    result$geneID <- if (is.list(x$intersection)) {
      vapply(x$intersection, paste, collapse = "/", FUN.VALUE = "")
    } else gsub(",[[:space:]]*", "/", as.character(x$intersection))
  } else if (is.list(x$intersections) && !is.null(metadata$genes_metadata$query)) {
    result$geneID <- vapply(seq_len(nrow(x)), function(i) {
      input <- metadata$genes_metadata$query[[result$query[i]]]$ensgs
      evidence <- x$intersections[[i]]
      if (length(input) != length(evidence) || !length(input)) return(NA_character_)
      paste(unlist(input)[lengths(evidence) > 0L], collapse = "/")
    }, character(1L))
  }
  attr(result, "enrichment_provenance") <- list(source = "g:Profiler",
    correction = metadata$query_metadata$significance_threshold_method,
    release = metadata$version, metadata = metadata,
    report_sha256 = if (!is.null(file)) digest::digest(file, file = TRUE, algo = "sha256"))
  result
}
