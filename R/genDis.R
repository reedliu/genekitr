#' Find human gene-disease associations in large cohorts
#'
#' Query gene-burden associations and expert-curated clinical validity.
#' @param gene Human gene symbols, Entrez IDs or Ensembl gene IDs. Mix ID
#'   types in one call. Omit to list available diseases and phenotypes.
#' @param disease Cross-database IDs use \code{\link{transDiseaseId}} when unambiguous.
#'   One disease name or ontology ID, such as
#'   \code{"type 2 diabetes"} or \code{"MONDO_0005148"}. Use
#'   \code{output = "choices"} with a gene to see its reported diseases and
#'   select a \code{disease_id} under the same source and quality settings.
#' @param source Data resources. The default queries \code{"opentargets"} for
#'   gene-burden results and \code{"clingen"} for expert curations.
#'   The \code{study} column names the project or ClinGen expert panel.
#' @param output Use \code{"simple"} for the main statistics or \code{"full"}
#'   for cohort, ancestry, confidence intervals where reported, original trait
#'   identifiers, PMIDs and evidence links. Use \code{"choices"} to list reported
#'   diseases for the selected gene and evidence sources.
#' @param quality Use \code{"high"} (default) for ClinGen Definitive and
#'   Strong assertions, or \code{"all"} to include every reported classification.
#'   Both settings validate source identifiers and remove duplicate rows.
#' @return A data frame ordered by input gene and P value. Read
#'   \code{attr(x, "queries")} for ID resolution and reporting status and
#'   \code{attr(x, "provenance")} for release, source and checksum.
#'   Read \code{attr(x, "excluded_evidence")} for excluded rows and reasons.
#'   Without a gene, returns the catalog of reported disease and phenotype IDs.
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
#'   Use Open Targets to find cohort associations. Check ClinGen for expert
#'   assessment of the same gene, disease and mode of inheritance.
#'   A \code{Definitive} classification applies to that relationship.
#'   Assess each specific variant separately using its variant-level evidence,
#'   for example by reviewing the matching ClinVar record and submissions.
#'   For ClinGen, \code{no_report} can mean that the pair awaits expert
#'   review. Use \code{quality = "all"} or the \code{excluded_evidence}
#'   attribute to check classifications omitted by the default filter.
#'   If a requested source fails, the other results carry a warning and
#'   the audit records \code{source_unavailable}.
#' @seealso \code{\link{genGwas}()}, \code{\link{genQtl}()}\cr
#'   \href{https://reedliu.github.io/genekitr/variants.html#gendis}{Online function guide}
#' @examples
#' \dontrun{
#' genDis("GIGYF1", output = "choices")
#' x <- genDis("GIGYF1", disease = "MONDO_0005148", output = "full")
#' attr(x, "queries")[c("gene", "source", "status")]
#' b <- genDis("BRCA2", output = "full")
#' subset(b, source == "clingen",
#'        select = c(gene, disease, classification, inheritance, evidence_url))
#' m <- genDis("MLH1", source = "clingen")
#' attr(m, "excluded_evidence")
#' }
#' @export
genDis <- function(gene = NULL, disease = NULL, source = c("opentargets", "clingen"),
                   output = c("simple", "full", "choices"), quality = c("high", "all")) {
  output <- match.arg(output)
  quality <- match.arg(quality)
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

  tables <- lapply(sources[source], function(read) tryCatch(read(), error = identity))
  unavailable <- vapply(tables, inherits, logical(1L), "error")
  if (all(unavailable)) stop(paste(vapply(tables, conditionMessage, character(1L)),
                                   collapse = "\n"), call. = FALSE)
  if (any(unavailable)) {
    details <- vapply(tables[unavailable], conditionMessage, character(1L))
    warning("Some sources are unavailable. ", paste(paste(names(details), details), collapse = " | "),
            call. = FALSE)
  }
  provenance <- lapply(tables, function(table) {
    if (inherits(table, "error")) return(list(status = "unavailable", reason = conditionMessage(table)))
    attr(table, "provenance")
  })
  records <- dplyr::bind_rows(tables[!unavailable], .id = "source")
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
  # Alternate assembly loci can share one authoritative HGNC identity.
  if ("clingen" %in% records$source) {
    ambiguous <- keys[which(!direct & mapping$status == "ambiguous")]
    if (length(ambiguous)) mapped <- rbind(mapped, disPrimaryLoci(ambiguous))
  }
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
  missing_hgnc <- character()
  if ("clingen" %in% records$source) {
    clinical <- records$source == "clingen"
    matches <- disClinGenTargets(targets$ensembl)
    records$ensembl[clinical] <- matches$ensembl[match(records$hgnc_id[clinical], matches$hgnc_id)]
    missing_hgnc <- setdiff(targets$ensembl, matches$ensembl)
  }
  selected <- records[records$ensembl %in% targets$ensembl, , drop = FALSE]
  selected$gene <- targets$gene[match(selected$ensembl, targets$ensembl)]
  reviewed <- selected
  review <- disReviewRecords(reviewed, quality)
  selected <- selected[is.na(review), , drop = FALSE]
  rank <- log10(selected$p_mantissa) + selected$p_exponent
  selected <- selected[order(match(selected$ensembl, targets$ensembl), rank,
                             selected$source, selected$record_id), , drop = FALSE]
  simple <- c("gene", "disease", "disease_id", "source", "study", "evidence_type",
              "classification", "inheritance", "variant_set", "cases", "effect", "effect_type", "p")
  simple <- intersect(simple, names(selected))
  result <- switch(output,
    simple = selected[simple],
    full = selected[c(simple, setdiff(names(selected), simple))],
    choices = unique(selected[c("gene", "disease", "disease_id", "source")]))
  rownames(result) <- NULL

  audit <- dplyr::bind_rows(lapply(source, function(s) {
    out <- queries[match(gene, queries$input), , drop = FALSE]
    reported <- out$ensembl %in% selected$ensembl[selected$source == s]
    status <- ifelse(reported, "reported", "no_report")
    filtered <- out$ensembl %in% reviewed$ensembl[reviewed$source == s]
    status[!reported & filtered] <- "excluded_evidence"
    if (s == "clingen") status[out$ensembl %in% missing_hgnc] <- "unresolved_hgnc"
    if (unavailable[[s]]) status[] <- "source_unavailable"
    out$status[out$status == "resolved"] <- status[out$status == "resolved"]
    out$source <- s
    out
  }))
  if (any(audit$status != "reported")) {
    message("Some queries have no reported result. See attr(result, \"queries\") for their status.")
  }
  excluded <- reviewed[!is.na(review), intersect(
    c("gene", "ensembl", "hgnc_id", "disease", "disease_id", "source", "study",
      "classification", "inheritance", "record_id", "evidence_url"), names(reviewed)), drop = FALSE]
  excluded$reason <- review[!is.na(review)]
  attr(result, "excluded_evidence") <- excluded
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
  matches <- disMatchCode(disease, catalog$disease_id)
  if (any(matches)) return(unique(catalog$disease_id[matches]))
  if (code %in% catalog$disease_id) return(code)
  raw <- unique(records$disease_id[toupper(records$original_disease_id) %in% code])
  if (length(raw)) return(raw)
  if (!is.null(matches)) stop("Unknown disease or phenotype ID '", disease,
                              "'. Run genDis() for available names.", call. = FALSE)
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
