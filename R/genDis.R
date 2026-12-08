#' Find human gene-disease associations in large cohorts
#'
#' Query reported gene-level associations from human sequencing studies.
#' @param gene Human gene symbols, Entrez IDs or Ensembl gene IDs. Mix ID
#'   types in one call. Omit to list available diseases and phenotypes.
#' @param disease One disease name or ontology ID, such as
#'   \code{"type 2 diabetes"} or \code{"MONDO_0005148"}. Omit to see all
#'   reported phenotypes for the requested genes.
#' @param source One or more data resources. Currently \code{"opentargets"}
#'   uses the Open Targets gene-burden release. The \code{study} column names
#'   the contributing project within that release.
#' @param output Use \code{"simple"} for the main statistics or \code{"full"}
#'   for cohort, ancestry, confidence intervals where reported, original trait
#'   identifiers, PMIDs and evidence links.
#' @return A data frame ordered by input gene and P value. Read
#'   \code{attr(x, "queries")} for ID resolution and reporting status and
#'   \code{attr(x, "provenance")} for release, source and checksum.
#'   Without a gene, returns the disease and phenotype catalog.
#' @details Install the optional \pkg{duckdb} package to read the Open Targets
#'   snapshot. The first call caches the versioned file. Exact phenotype labels
#'   can correspond to several ontology IDs, all of which are retained. A
#'   partial name must identify one ontology ID.
#'
#'   Results represent published associations. \code{no_report} means the
#'   release has no matching record. Original study data are needed to
#'   establish whether the pair was tested. The \code{effect_type} column
#'   indicates whether the reported estimate is a beta coefficient or odds
#'   ratio (OR). Compare effect estimates only for compatible study models
#'   and populations. Several reports can reuse the same UK Biobank cohort.
#' @seealso \code{\link{genGwas}()}, \code{\link{genQtl}()}\cr
#'   \href{https://reedliu.github.io/genekitr/variants.html#gendis}{Online function guide}
#' @examples
#' \dontrun{
#' genDis("GIGYF1", disease = "type 2 diabetes")
#' genDis(c("BRCA2", "ENSG00000146830"), output = "full")
#' }
#' @export
genDis <- function(gene = NULL, disease = NULL, source = "opentargets",
                   output = c("simple", "full")) {
  output <- match.arg(output)
  sources <- disSources()
  source <- unique(tolower(disInput(source, "source")))
  unknown <- setdiff(source, names(sources))
  if (length(unknown)) {
    stop("Unknown disease source: ", paste(unknown, collapse = ", "),
         ". Available: ", paste(names(sources), collapse = ", "), ".", call. = FALSE)
  }
  if (!is.null(gene)) gene <- disInput(gene, "gene")
  if (!is.null(disease)) {
    disease <- disInput(disease, "disease")
    if (length(disease) != 1L) stop("Supply one disease name or ID.", call. = FALSE)
  }

  tables <- lapply(sources[source], function(read) read())
  provenance <- lapply(tables, attr, "provenance")
  records <- dplyr::bind_rows(tables, .id = "source")
  catalog <- unique(records[c("disease", "disease_id")])
  catalog <- catalog[order(catalog$disease, catalog$disease_id), , drop = FALSE]
  if (!is.null(disease)) {
    disease_ids <- disDiseaseIds(disease, catalog, records)
    records <- records[records$disease_id %in% disease_ids, , drop = FALSE]
    catalog <- catalog[catalog$disease_id %in% disease_ids, , drop = FALSE]
  }
  if (is.null(gene)) {
    rownames(catalog) <- NULL
    attr(catalog, "provenance") <- provenance
    return(catalog)
  }

  keys <- unique(gene)
  mapped <- transId(keys, c("symbol", "ensembl"), org = "human", unique = TRUE,
                    keepNA = TRUE, symbol_conflicts = "abstain",
                    alias_policy = "nomenclature")
  # An explicit Ensembl ID can still be reported in an older evidence release.
  direct <- grepl("^ENSG[0-9]{11}(\\.[0-9]+)?$", keys, ignore.case = TRUE)
  ensembl <- sub("\\.[0-9]+$", "", toupper(keys))
  mapping <- attr(mapped, "mapping_audit")$status
  annotation <- attr(mapped, "annotation_version")
  mapped <- unique(mapped[c("input_id", "symbol", "ensembl")])
  mapped$ensembl <- sub("\\.[0-9]+$", "", mapped$ensembl)
  queries <- lapply(seq_along(keys), function(i) {
    rows <- mapped[mapped$input_id == keys[i] & !is.na(mapped$input_id), , drop = FALSE]
    candidates <- unique(stats::na.omit(rows$ensembl))
    if (direct[i]) candidates <- ensembl[i]
    id <- if (length(candidates) == 1L) candidates else NA_character_
    symbols <- unique(stats::na.omit(rows$symbol[rows$ensembl %in% id]))
    symbol <- if (length(symbols) == 1L) symbols else id
    ambiguous <- length(candidates) > 1L || isTRUE(mapping$status[i] == "ambiguous")
    status <- if (!is.na(id)) "resolved" else if (ambiguous) "ambiguous_gene" else "unresolved_gene"
    data.frame(input = keys[i], gene = symbol, ensembl = id,
               status = status, stringsAsFactors = FALSE)
  })
  queries <- do.call(rbind, queries)
  # Repeated or equivalent inputs share the result rows and keep their own audit.
  targets <- queries[!is.na(queries$ensembl) & !duplicated(queries$ensembl), , drop = FALSE]
  selected <- records[records$ensembl %in% targets$ensembl, , drop = FALSE]
  selected$gene <- targets$gene[match(selected$ensembl, targets$ensembl)]
  rank <- log10(selected$p_mantissa) + selected$p_exponent
  selected <- selected[order(match(selected$ensembl, targets$ensembl), rank,
                             selected$source, selected$record_id), , drop = FALSE]
  simple <- c("gene", "disease", "disease_id", "study", "variant_set", "cases", "effect", "effect_type", "p")
  result <- selected[if (output == "simple") simple else c(simple, setdiff(names(selected), simple))]
  rownames(result) <- NULL

  audit <- dplyr::bind_rows(lapply(source, function(s) {
    out <- queries[match(gene, queries$input), , drop = FALSE]
    reported <- out$ensembl %in% selected$ensembl[selected$source == s]
    out$status[out$status == "resolved"] <- ifelse(reported[out$status == "resolved"],
                                                   "reported", "no_report")
    out$source <- s
    out
  }))
  if (any(audit$status != "reported")) {
    message("Some queries have no reported result. See attr(result, \"queries\") for their status.")
  }
  attr(result, "queries") <- audit
  attr(result, "provenance") <- c(provenance, list(gene_annotation = annotation))
  result
}

disInput <- function(x, name) {
  if (!is.character(x) || !length(x) || !is.null(dim(x)) || anyNA(x) ||
      any(!nzchar(trimws(x)))) {
    stop("Supply non-empty text for '", name, "'.", call. = FALSE)
  }
  trimws(x)
}

disDiseaseIds <- function(disease, catalog, records) {
  code <- sub("^(MONDO|EFO|HP):", "\\1_", toupper(disease))
  if (code %in% catalog$disease_id) return(code)
  raw <- unique(records$disease_id[toupper(records$original_disease_id) %in% code])
  if (length(raw)) return(raw)
  labels <- biosampleKey(catalog$disease)
  query <- biosampleKey(disease)
  exact <- unique(catalog$disease_id[labels == query])
  if (length(exact)) return(exact)
  if (nchar(query) >= 3L && !grepl("^[A-Z][A-Z0-9]*[:_][0-9]+$", code)) {
    partial <- grepl(query, labels, fixed = TRUE)
    ids <- unique(catalog$disease_id[partial])
    if (length(ids) == 1L) return(ids)
    if (length(ids) > 1L) {
      choices <- unique(paste0(catalog$disease[partial], " (", catalog$disease_id[partial], ")"))
      stop("Disease name matches multiple phenotypes. Choose an ID: ",
           paste(utils::head(choices, 6L), collapse = ", "), ".", call. = FALSE)
    }
  }
  suggestions <- biosampleSuggestions(query, catalog$disease, labels)
  hint <- if (length(suggestions)) paste0(" Similar names: ", paste(unique(suggestions), collapse = ", "), ".")
  stop("Unknown disease or phenotype '", disease, "'.", hint, " Run genDis() for available names.",
       call. = FALSE)
}
