#' Find experimentally reported protein partners
#'
#' Search curated protein interactions for human or mouse genes. Inspect the
#' experiments behind each pair and use their publication IDs to follow up.
#' @param gene One or more gene symbols or IDs accepted by \code{transId()}.
#' @param partner Optional gene symbols or IDs to restrict the returned pairs.
#' @param org Species, \code{"human"} or \code{"mouse"}.
#' @param source One or both of \code{"intact"} and \code{"biogrid"}.
#' @param output Use \code{"simple"} for one row per query gene and partner or
#'   \code{"full"} for source records, methods, protein IDs and citations.
#' @return A data frame. In the simple table, \code{studies} counts distinct
#'   PubMed IDs across sources and \code{records} counts curated entries.
#'   \code{evidence} gives the most specific evidence type available for the
#'   pair. The full table has one row per record and includes source record and
#'   publication links. The \code{queries} and \code{provenance} attributes
#'   record mapping, search status and data sources.
#' @details The first BioGRID query downloads a fixed, cached species snapshot.
#'   IntAct searches its live index. Save the full result with \code{saveRDS()}
#'   to preserve the evidence and retrieval dates. Positive, same-species
#'   protein interactions are retained. BioGRID physical evidence can include
#'   co-complex observations. IntAct direct interaction uses the source's direct
#'   annotation with no complex expansion. Physical association and association
#'   are broader evidence. Consult the method, host and mutation fields before
#'   applying a result to a specific system. A successful empty search reports
#'   \code{no_record}. Failed sources are shown as \code{source_unavailable}.
#' @seealso \code{plotPPI()}, \code{genProt()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/ppi.html#genppi}{Online function guide}
#' @examples
#' \dontrun{
#' genPPI("CD274", partner = "PDCD1")
#' genPPI("Cd274", partner = "Pdcd1", org = "mouse", output = "full")
#' }
#' @export
genPPI <- function(gene, partner = NULL, org = c("human", "mouse"),
                   source = c("intact", "biogrid"), output = c("simple", "full")) {
  org <- match.arg(org)
  source <- unique(match.arg(source, c("intact", "biogrid"), several.ok = TRUE))
  output <- match.arg(output)
  input <- ppiInput(gene)
  targets <- if (!is.null(partner)) ppiInput(partner)
  mapped <- ppiResolve(unique(c(input, targets)), org)
  queries <- mapped[match(input, mapped$input), , drop = FALSE]
  target_map <- mapped[match(targets, mapped$input), , drop = FALSE]
  if (!is.null(partner) && !any(!is.na(target_map$gene))) {
    stop("None of the partner IDs resolved to one gene in ", org, ".", call. = FALSE)
  }
  symbols <- unique(stats::na.omit(queries$gene))
  entries <- list()
  audits <- list()
  provenance <- list(annotation = attr(mapped, "annotation"))
  for (database in source) {
    if (database == "biogrid" && length(symbols)) {
      reference <- tryCatch(ppiBioGRID(org), error = identity)
    }
    for (symbol in symbols) {
      rows <- if (database == "intact") {
        tryCatch(ppiIntAct(symbol, org), error = identity)
      } else reference
      status <- "source_unavailable"
      problem <- if (inherits(rows, "error")) conditionMessage(rows)
      if (is.null(problem)) {
        provenance[[database]] <- attr(rows, "provenance", exact = TRUE)
        records <- ppiOrient(rows, symbol, target_map$gene)
        status <- if (nrow(records)) "reported" else "no_record"
        entries[[length(entries) + 1L]] <- records
      }
      audits[[length(audits) + 1L]] <- data.frame(gene = symbol, source = database,
        status = status, problem = if (is.null(problem)) NA_character_ else problem)
    }
  }
  details <- dplyr::bind_rows(c(list(ppiOrient(ppiEmpty(), "", NULL)), entries))
  audit <- dplyr::bind_rows(audits)
  if (nrow(audit) && any(audit$status == "source_unavailable")) {
    failed <- unique(audit$source[audit$status == "source_unavailable"])
    warning("PPI data unavailable for some queries (", paste(failed, collapse = ", "),
            "). See attr(x, 'queries') for details.", call. = FALSE)
  }
  if (!length(symbols) || anyNA(queries$gene)) {
    message("Some query IDs did not resolve. See attr(x, 'queries').")
  }
  if (nrow(audit)) {
    queries <- merge(queries, audit, by = "gene", all.x = TRUE, sort = FALSE,
                     suffixes = c("_mapping", ""))
    queries$status[is.na(queries$status)] <- queries$status_mapping[is.na(queries$status)]
    queries$status_mapping <- NULL
  }
  details$record_url <- ifelse(details$source == "IntAct",
    paste0("https://www.ebi.ac.uk/intact/details/interaction/", details$record_id),
    paste0("https://thebiogrid.org/interaction/", details$record_id))
  details$pubmed_url <- rep(NA_character_, nrow(details))
  known <- which(!is.na(details$pmid))
  details$pubmed_url[known] <- paste0("https://pubmed.ncbi.nlm.nih.gov/", details$pmid[known], "/")
  result <- if (output == "simple") ppiSummarize(details) else details
  rownames(result) <- NULL
  attr(result, "org") <- org
  attr(result, "queries") <- queries
  attr(result, "partner_mapping") <- target_map
  attr(result, "provenance") <- provenance
  result
}

ppiInput <- function(x) {
  if (!(is.character(x) || (is.numeric(x) && all(is.finite(x)))) || !length(x) ||
      !is.null(dim(x)) || anyNA(x) || any(!nzchar(trimws(x)))) {
    stop("Supply nonempty gene symbols or IDs.", call. = FALSE)
  }
  unique(trimws(as.character(x)))
}

ppiResolve <- function(ids, org) {
  mapped <- transId(ids, "symbol", org = org, keepNA = TRUE, unique = FALSE,
                    symbol_conflicts = "abstain", alias_policy = "nomenclature")
  labels <- lapply(ids, function(id) unique(stats::na.omit(mapped$symbol[mapped$input_id %in% id])))
  statuses <- attr(mapped, "mapping_audit", exact = TRUE)
  ambiguous <- lengths(labels) > 1L
  if (is.data.frame(statuses) && nrow(statuses) == length(ids)) {
    ambiguous <- ambiguous | statuses$status %in% "ambiguous"
  }
  gene <- vapply(labels, function(values) {
    if (length(values) == 1L) values else NA_character_
  }, character(1L))
  gene[ambiguous] <- NA_character_
  result <- data.frame(input = ids, gene = gene,
    status = ifelse(!is.na(gene), "resolved", ifelse(ambiguous, "ambiguous_gene", "unresolved_gene")))
  attr(result, "annotation") <- attr(mapped, "annotation_version", exact = TRUE)
  result
}

ppiEmpty <- function() {
  fields <- c("gene_a", "gene_b", "protein_a", "protein_b", "source", "imported_from", "evidence",
              "method", "pmid", "record_id", "host", "expansion", "mutant")
  as.data.frame(stats::setNames(rep(list(character()), length(fields)), fields))
}

ppiOrient <- function(x, symbol, partners) {
  # Canonicalize the query side while keeping the raw protein identifiers.
  first <- which(toupper(x$gene_a) == toupper(symbol))
  second <- which(toupper(x$gene_b) == toupper(symbol) & toupper(x$gene_a) != toupper(symbol))
  a <- x[first, , drop = FALSE]
  b <- x[second, , drop = FALSE]
  b[c("gene_a", "gene_b", "protein_a", "protein_b")] <- b[c("gene_b", "gene_a", "protein_b", "protein_a")]
  rows <- rbind(a, b)
  if (length(partners)) rows <- rows[toupper(rows$gene_b) %in% toupper(stats::na.omit(partners)), , drop = FALSE]
  rows$gene_a <- rep(symbol, nrow(rows))
  names(rows)[1:4] <- c("gene", "partner", "protein", "partner_protein")
  unique(rows)
}

ppiSummarize <- function(details) {
  if (!nrow(details)) {
    return(data.frame(gene = character(), partner = character(), evidence = character(),
                      studies = integer(), records = integer(), sources = character()))
  }
  labels <- c("Direct interaction", "Physical association", "Association")
  grouped <- dplyr::group_by(details, .data$gene, .data$partner)
  out <- dplyr::summarise(grouped, evidence = labels[min(match(.data$evidence, labels))],
    studies = dplyr::n_distinct(.data$pmid, na.rm = TRUE),
    records = dplyr::n_distinct(.data$source, .data$record_id),
    sources = paste(sort(unique(.data$source)), collapse = "; "), .groups = "drop")
  as.data.frame(out[order(out$gene, -out$studies, -out$records, out$partner), , drop = FALSE])
}
