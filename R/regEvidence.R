#' Trace a regulatory result to its original study
#'
#' Retrieve the relevant perturbation contrasts and literature for one pair from
#' \code{genReg()}. The query uses the same organisms, sources, cells and cutoff.
#'
#' @param x A data frame returned by \code{genReg()}.
#' @param gene The responding gene.
#' @param regulator The candidate regulator. See \code{unique(x[c("gene", "regulator")])}
#'   for the available pairs.
#' @return A data frame of experiments and literature references. Experiment
#'   rows include expression changes and links to original studies when known.
#'   Online queries fill missing study PMIDs from GEO when available.
#'   GPSAdb rows also include a link to the dataset view. TRRUST references
#'   come from the Genekitr release. CollecTRI PubMed links are looked up in
#'   OmniPath when you request the pair, including self-regulatory relationships.
#'   For expanded human upstream results, \code{same_study} flags records
#'   linked by accession, PMID or a cross-database match.
#' @seealso \code{\link{genReg}()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/genreg.html#evidence}{Online function guide}
#' @export
#' @examples
#' \donttest{
#' x <- genReg("TP53", direction = "upstream")
#' regEvidence(x, gene = "TP53", regulator = "JUN")
#' }
regEvidence <- function(x, gene, regulator) {
  info <- attr(x, "provenance")
  if (!is.data.frame(x) || !all(c("gene", "regulator") %in% names(x)) ||
      is.null(info$query_source)) {
    stop("Supply a result from genReg().", call. = FALSE)
  }
  if (!is.character(gene) || length(gene) != 1L || is.na(gene) ||
      !is.character(regulator) || length(regulator) != 1L || is.na(regulator)) {
    stop("Supply one responding gene and one regulator.", call. = FALSE)
  }
  gene <- toupper(trimws(gene))
  regulator <- toupper(trimws(regulator))
  matches <- toupper(x$gene) == gene & toupper(x$regulator) == regulator
  selected <- x[which(matches), , drop = FALSE]
  if (!nrow(selected)) {
    candidates <- x$regulator[which(toupper(x$gene) == gene)]
    hint <- if (length(candidates)) paste0(" Regulators for ", gene, ".", choiceExamples(candidates))
    stop("Choose a gene and regulator pair from the result.", hint,
         ' Run unique(x[c("gene", "regulator")]) for all pairs.', call. = FALSE)
  }

  upstream <- identical(info$direction, "upstream") || "upstream" %in% selected$direction
  species <- if (is.null(info$species)) "human" else info$species
  source <- if (length(info$query_source) > 1L) "all" else tolower(info$query_source)
  full <- genReg(if (upstream) gene else regulator, cell = info$cell, output = "full",
                 padj = info$padj, direction = if (upstream) "upstream" else "downstream",
                 source = source, species = species)
  current <- attr(full, "provenance")
  if (!identical(info$version, current$version) || !identical(info$sources, current$sources) ||
      (upstream && !identical(info$reverse_version, current$reverse_version))) {
    stop("The regulation release changed. Run genReg() again before retrieving evidence.", call. = FALSE)
  }
  full <- full[which(toupper(full$gene) == gene & toupper(full$regulator) == regulator), , drop = FALSE]

  study_value <- function(field) regStudyField(full, field)
  databases <- study_value("source")
  datasets <- study_value("dataset")
  gpsadb <- databases == "GPSAdb" & !is.na(datasets)
  dataset_url <- rep(NA_character_, nrow(full))
  dataset_url[gpsadb] <- paste0("https://gpsadb.gzdlab.com/dataset/", datasets[gpsadb])
  original_url <- study_value("accession_url")
  accession <- study_value("accession")
  pmid <- study_value("pmid")
  online <- is.null(getOption("genekitr.reg_reference"))
  if (online) {
    missing <- which((is.na(pmid) | pmid == "") & grepl("^GSE[0-9]+$", accession))
    if (length(missing)) {
      pmid[missing] <- unname(regGeoPmids(accession[missing]))
    }
  }
  has_study <- is.na(original_url) & !is.na(pmid) & grepl("^[0-9]+$", pmid)
  original_url[has_study] <- paste0("https://pubmed.ncbi.nlm.nih.gov/", pmid[has_study], "/")
  experiments <- data.frame(evidence_type = rep("Perturbation", nrow(full)), source = databases,
    dataset = datasets, accession = accession, pmid = pmid,
    cell = study_value("cell"), method = study_value("method"), log2fc = full$log2fc, padj = full$padj,
    evidence = full$evidence, original_url = original_url, dataset_url = dataset_url)
  if ("overlap_candidate" %in% names(full)) experiments$overlap_candidate <- full$overlap_candidate
  groups <- study_value("study_group")
  if (any(!is.na(groups))) {
    shared <- duplicated(groups) | duplicated(groups, fromLast = TRUE)
    experiments$same_study <- ifelse(is.na(groups), NA, shared)
  }

  literature <- dplyr::bind_rows(lapply(full$metadata, function(study) {
    dplyr::bind_rows(lapply(study$trrust$citations, function(citation) {
      data.frame(evidence_type = "Literature", source = "TRRUST", pmid = citation$pmid,
        literature_direction = study$trrust$direction, context = citation$context,
        model = if (is.null(citation$model)) NA_character_ else citation$model,
        condition = if (is.null(citation$condition)) NA_character_ else citation$condition,
        same_study = if (is.null(citation$same_study)) NA else citation$same_study,
        original_url = paste0("https://pubmed.ncbi.nlm.nih.gov/", citation$pmid, "/"))
    }))
  }))
  signs <- unique(stats::na.omit(c(full$collectri, sub("^CollecTRI / ", "",
    grep("^CollecTRI / ", selected$literature, value = TRUE)))))
  if (length(signs)) {
    pmids <- if (online) regCollectriPmids(gene, regulator) else character()
    urls <- if (length(pmids)) paste0("https://pubmed.ncbi.nlm.nih.gov/", pmids, "/") else
      "https://doi.org/10.1093/nar/gkad841"
    literature <- dplyr::bind_rows(literature, data.frame(
      evidence_type = "Literature", source = "CollecTRI", pmid = if (length(pmids)) pmids else NA_character_,
      literature_direction = paste(signs, collapse = " / "), original_url = urls))
  }
  result <- dplyr::bind_rows(experiments, unique(literature))
  if (nrow(result)) {
    result <- result[!vapply(result, function(column) all(is.na(column)), logical(1L))]
  }
  attr(result, "gene") <- gene
  attr(result, "regulator") <- regulator
  attr(result, "provenance") <- current
  result
}

regStudyField <- function(x, field) {
  if (field %in% names(x)) return(as.character(x[[field]]))
  vapply(x$metadata, function(study) {
    if (is.null(study[[field]])) NA_character_ else as.character(study[[field]])
  }, character(1L))
}

regCollectriPmids <- function(gene, regulator) {
  url <- paste0("https://omnipathdb.org/interactions?datasets=collectri&resources=CollecTRI",
                "&genesymbols=1&fields=references&loops=1&sources=", curl::curl_escape(regulator),
                "&targets=", curl::curl_escape(gene))
  records <- tryCatch({
    response <- curl::curl_fetch_memory(url, curl::new_handle(connecttimeout = 3L, timeout = 6L))
    if (response$status_code != 200L) return(character())
    utils::read.delim(text = rawToChar(response$content), quote = "", colClasses = "character")
  }, error = function(error) NULL)
  if (!all(c("source_genesymbol", "target_genesymbol", "references") %in% names(records))) {
    return(character())
  }
  references <- records$references[which(toupper(records$source_genesymbol) == regulator &
                                           toupper(records$target_genesymbol) == gene)]
  citations <- unlist(strsplit(stats::na.omit(references), ";", fixed = TRUE), use.names = FALSE)
  unique(sub("^CollecTRI:", "", grep("^CollecTRI:[0-9]+$", citations, value = TRUE)))
}

regGeoPmids <- function(accessions) {
  series <- unique(accessions)
  pmids <- stats::setNames(rep(NA_character_, length(series)), series)
  for (batch in split(series, ceiling(seq_along(series) / 100L))) {
    ids <- sprintf("%.0f", 200000000 + as.numeric(sub("^GSE", "", batch)))
    url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                  "?db=gds&retmode=json&tool=genekitr&id=", paste(ids, collapse = ","))
    records <- tryCatch({
      response <- curl::curl_fetch_memory(url, curl::new_handle(connecttimeout = 3L, timeout = 6L))
      if (response$status_code != 200L) NULL else
        jsonlite::fromJSON(rawToChar(response$content), simplifyVector = FALSE)$result
    }, error = function(error) NULL)
    for (id in ids) {
      record <- records[[id]]
      accession <- record$accession
      if (length(accession) != 1L || !accession %in% batch) next
      references <- unlist(record$pubmedids, use.names = FALSE)
      references <- unique(references[grepl("^[0-9]+$", references)])
      if (length(references)) pmids[[accession]] <- paste(references, collapse = ";")
    }
  }
  pmids[accessions]
}
