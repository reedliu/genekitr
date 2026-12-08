#' Retry unavailable gene context sources
#'
#' @param x A result from \code{genContext()}.
#' @param source Optional atlas names or \code{"PubMed"}. By default, retry
#'   all unavailable atlas and literature queries. Read \code{x$problems$source}
#'   to find the labels of unavailable sources.
#' @return An updated gene context. Successful measurements and local
#'   evidence are retained. Remaining source or ID issues stay in
#'   \code{$problems}.
#' @seealso \code{\link{genContext}()}
#' @export
retryContext <- function(x, source = NULL) {
  request <- attr(x, "request", exact = TRUE)
  if (!inherits(x, "genekitr_context") || is.null(request)) {
    stop("Supply a result from this version of genContext().", call. = FALSE)
  }
  allowed <- c(request$plan$atlas, if (length(request$literature)) "PubMed")
  if (!is.null(source) && (!is.character(source) || anyNA(source) || any(!source %in% allowed))) {
    stop("Choose a source from the original atlas or PubMed query.",
         choiceExamples(allowed), " See x$problems for failed lookups.", call. = FALSE)
  }
  failed <- intersect(source %||% allowed, x$problems$source)
  if (!length(failed)) return(x)
  org <- attr(x, "provenance", exact = TRUE)$organism
  batch <- !is.null(x$genes)
  genes <- if (batch) x$genes else list(x)
  for (atlas in intersect(failed, request$plan$atlas)) {
    unavailable <- vapply(genes, function(gene) {
      identical(gene$atlas[[atlas]]$status, "unavailable")
    }, logical(1L))
    indices <- which(unavailable)
    if (!length(indices)) next
    ids <- vapply(genes[indices], "[[", character(1L), "gene_id")
    idx <- match(atlas, request$plan$atlas)
    plan <- request$plan
    plan$atlas <- plan$atlas[idx]
    plan$providers <- plan$providers[idx]
    items <- contextAtlases(ids, plan, org, request$study, request$tissue, request$cell)
    for (i in seq_along(indices)) genes[[indices[i]]]$atlas[[atlas]] <- items[[i]][[atlas]]
  }
  genes <- lapply(genes, function(gene) {
    if ("PubMed" %in% failed && identical(gene$literature$status, "unavailable")) {
      gene$literature <- contextLiterature(gene$gene_id, gene$atlas, request$literature)
    }
    contextOnlineEvidence(gene, request$plan, request$study, request$tissue, request$cell, request$literature)
  })
  if (batch) {
    x$genes <- genes
    keys <- ifelse(is.na(x$mapping$gene), x$mapping$input_id, x$mapping$gene)
    x$evidence <- dplyr::bind_rows(lapply(seq_along(keys), function(i) {
      identity <- x$mapping$input_id[i]
      result <- if (!is.na(keys[i])) genes[[keys[i]]]$evidence
      id_rows <- unique(x$evidence[x$evidence$input_id %in% identity &
                           x$evidence$basis == "Identifier mapping", names(result %||% contextIdEvidence(""))])
      rows <- dplyr::bind_rows(id_rows, result)
      if (!NROW(rows)) rows <- contextIdEvidence(x$mapping$status[i])
      data.frame(input_id = identity, gene = x$mapping$gene[i], rows)
    }))
  } else {
    x <- genes[[1L]]
    keys <- x$gene_id
  }
  problems <- dplyr::bind_rows(lapply(seq_along(keys), function(i) {
    result <- if (!batch) x else if (!is.na(keys[i])) genes[[keys[i]]]
    contextProblems(x$mapping$input_id[i], x$mapping$gene[i], result, x$mapping$status[i],
                    attr(x$mapping, "annotation_error"))
  }))
  x$problems <- if (nrow(problems)) problems
  x
}
