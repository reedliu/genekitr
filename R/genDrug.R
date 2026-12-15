#' Look up drugs and clinical reports for human gene targets
#'
#' @param gene One or more human gene symbols or IDs accepted by \code{transId()}.
#' @param disease Cross-database IDs use \code{\link{transDiseaseId}} when unambiguous.
#'   Optional disease name or ontology ID. A partial name must
#'   match one disease. Start with \code{output = "choices"} to see the
#'   indications reported for the specified gene. Use \code{disease_id} from
#'   that table when several indications match. Where an ID is unavailable,
#'   use the reported disease name.
#' @param output Use \code{"simple"} for drug, mechanism, and indication
#'   summaries, \code{"full"} for stable identifiers and source links, or
#'   \code{"choices"} for a table of indication names and IDs.
#' @return With \code{output = "choices"}, a data frame with gene, disease
#'   name and disease ID. Other outputs have one row per target, drug,
#'   disease and mechanism.
#'   \code{attr(x, "clinical_reports")} provides original report IDs, reported
#'   stages, trial status, stop reasons and publication identifiers.
#'   \code{attr(x, "queries")} gives gene resolution and source coverage.
#'   \code{attr(x, "provenance")} records the Open Targets data release.
#' @details \code{indication_stage} is the most advanced development stage
#'   represented by Open Targets reports for the disease. Consult registry
#'   and regulatory records for current status. \code{mechanism_source}
#'   identifies manual curation or electronic inference. Use trial outcome
#'   publications to assess efficacy and safety.
#' @seealso \code{\link{genDis}()}, \code{\link{plotDis}()}\cr
#'   \href{https://reedliu.github.io/genekitr/variants.html#gendrug}{Online function guide}
#' @examples
#' \dontrun{
#' genDrug("TNFSF15", output = "choices")
#' x <- genDrug("TNFSF15", disease = "MONDO_0005101")
#' subset(attr(x, "clinical_reports"), drug_id == "CHEMBL5095370")
#' }
#' @export
genDrug <- function(gene, disease = NULL, output = c("simple", "full", "choices")) {
  gene <- unique(disInput(gene, "gene"))
  if (!is.null(disease)) disease <- disInput(disease, "disease")
  if (length(disease) > 1L) stop("Supply one disease name or ontology ID.", call. = FALSE)
  output <- match.arg(output)
  queries <- drugTargets(gene)
  annotation <- attr(queries, "annotation")
  client <- otClient()
  reports <- mechanisms <- list()
  for (id in unique(stats::na.omit(queries$ensembl))) {
    target <- NULL
    results <- otPages(function(index, size) {
      query <- sprintf(paste0("target(ensemblId:%s){ id approvedSymbol ",
                             "drugAndClinicalCandidates(page:{index:%d,size:%d}){count rows{",
                             "drug { id name maximumClinicalStage mechanismsOfAction { rows {",
                             "actionType mechanismOfAction curation targets { id } references { ids source urls }",
                             "} } } clinicalReports { id source title evidenceType clinicalStage qualityControls ",
                             "trialOverallStatus trialWhyStopped trialLiterature {id referenceType} ",
                             "diseases { diseaseFromSource disease {id name} } } } } }"),
                       otQuote(id), index, size)
      target <<- client(query)$target
      if (!is.null(target) && target$id != id) {
        stop("Open Targets returned a different gene.", call. = FALSE)
      }
      target$drugAndClinicalCandidates
    })
    selected <- queries$ensembl %in% id
    if (!is.null(target)) queries$gene[selected] <- target$approvedSymbol
    queries$drugs[selected] <- results$count
    queries$status[selected] <- if (!results$found) "target_not_found" else "no_matching_reports"
    for (entry in results$rows) {
      drug <- entry$drug
      for (report in entry$clinicalReports) {
        if (identical(report$evidenceType, "SAFETY") || "SAFETY_REPORT" %in% report$qualityControls) next
        items <- lapply(report$diseases, drugReportRow, id = id, drug = drug, report = report)
        reports <- c(reports, items)
      }
      hits <- Filter(function(x) id %in% vapply(x$targets, "[[", character(1), "id"),
                     drug$mechanismsOfAction$rows)
      mechanisms <- c(mechanisms, lapply(hits, drugMechanismRow, id = id, drug_id = drug$id))
    }
  }
  reports <- unique(dplyr::bind_rows(c(list(drugReportRow()[0, ]), reports)))
  mechanisms <- unique(dplyr::bind_rows(c(list(drugMechanismRow()[0, ]), mechanisms)))
  if (output == "choices") {
    rows <- unique(reports[c("ensembl", "disease", "disease_id")])
    rows$gene <- queries$gene[match(rows$ensembl, queries$ensembl)]
    rows <- unique(rows[c("gene", "disease", "disease_id")])
    if (!is.null(disease)) {
      keep <- disMatchCode(disease, rows$disease_id)
      if (is.null(keep)) keep <- grepl(biosampleKey(disease), biosampleKey(rows$disease), fixed = TRUE)
      rows <- rows[keep, , drop = FALSE]
    }
    rows <- rows[order(rows$gene, rows$disease, rows$disease_id), , drop = FALSE]
    rownames(rows) <- NULL
    attr(rows, "provenance") <- c(client(), list(gene_annotation = annotation))
    return(rows)
  }
  if (!is.null(disease)) {
    selected <- drugDiseaseMatch(disease, reports)
    if (!any(selected) && nrow(reports)) {
      labels <- unique(reports$disease[!is.na(reports$disease)])
      suggestions <- biosampleSuggestions(biosampleKey(disease), labels, biosampleKey(labels))
      message("No reported indication matched ", sQuote(disease), ".",
              choiceExamples(suggestions), " Use genDrug(gene, output = 'choices') for available indications.")
    }
    reports <- reports[selected, , drop = FALSE]
  } else if (interactive() && nrow(reports)) {
    message("Use genDrug(gene, output = 'choices') to list disease names and IDs for these genes.")
  }
  queries$reports <- vapply(queries$ensembl, function(id) {
    if (is.na(id)) return(0L)
    length(unique(reports$report_id[reports$ensembl %in% id]))
  }, integer(1))
  queries$status[queries$reports > 0] <- "reported"
  rows <- dplyr::summarise(reports, indication_stage = drugMaxStage(.data$stage, .data$quality_flags),
                           reports = dplyr::n_distinct(.data$report_id),
                           .by = c("ensembl", "drug_id", "drug", "drug_stage", "disease", "disease_id"))
  rows <- dplyr::left_join(rows, mechanisms, by = c("ensembl", "drug_id"),
                           relationship = "many-to-many")
  rows$gene <- queries$gene[match(rows$ensembl, queries$ensembl)]
  rows$drug_url <- paste0("https://platform.opentargets.org/drug/", rows$drug_id)[seq_len(nrow(rows))]
  rows <- rows[order(match(rows$ensembl, queries$ensembl), -rows$reports, rows$drug, rows$disease), ]
  visible <- c("gene", "drug", "disease", "action", "indication_stage", "mechanism_source", "reports")
  rows <- rows[if (output == "simple") visible else c(visible, setdiff(names(rows), visible))]
  rownames(rows) <- NULL
  attr(rows, "clinical_reports") <- reports
  attr(rows, "queries") <- queries
  attr(rows, "provenance") <- c(client(), list(gene_annotation = annotation, disease = disease))
  rows
}

drugTargets <- function(gene) {
  direct <- grepl("^ENSG[0-9]{11}(\\.[0-9]+)?$", gene, ignore.case = TRUE)
  queries <- data.frame(input = gene, gene = NA_character_, ensembl = NA_character_,
                        drugs = 0L, status = "unmapped")
  queries$ensembl[direct] <- sub("\\.[0-9]+$", "", toupper(gene[direct]))
  if (any(!direct)) {
    mapped <- transId(gene[!direct], c("symbol", "ensembl"), org = "human", unique = TRUE,
                      keepNA = TRUE, symbol_conflicts = "abstain", alias_policy = "nomenclature")
    attr(queries, "annotation") <- attr(mapped, "annotation_version")
    for (i in which(!direct)) {
      rows <- mapped[mapped$input_id %in% gene[i], ]
      id <- unique(stats::na.omit(sub("\\.[0-9]+$", "", rows$ensembl)))
      if (length(id) > 1L) queries$status[i] <- "ambiguous_gene"
      if (length(id) == 1L) queries$ensembl[i] <- id
    }
    audit <- attr(mapped, "mapping_audit")$status
    if (is.data.frame(audit) && nrow(audit) == sum(!direct)) {
      queries$status[which(!direct)[audit$status %in% "ambiguous"]] <- "ambiguous_gene"
    }
  }
  queries
}

drugReportRow <- function(item = list(), id = NA_character_, drug = list(), report = list()) {
  name <- otTake(item$disease, "name", otTake(item, "diseaseFromSource"))
  report_id <- otTake(report, "id")
  nct <- ifelse(grepl("^NCT[0-9]{8}$", toupper(report_id)), toupper(report_id), NA_character_)
  publications <- Filter(function(hit) hit$referenceType %in% c("RESULT", "DERIVED"),
                         report$trialLiterature)
  flags <- unlist(report$qualityControls)
  data.frame(ensembl = id, drug_id = otTake(drug, "id"), drug = otTake(drug, "name"),
             drug_stage = otTake(drug, "maximumClinicalStage"), disease = name,
             disease_id = otTake(item$disease, "id"), reported_disease = otTake(item, "diseaseFromSource"),
             report_id = report_id, source = otTake(report, "source"),
             title = otTake(report, "title"), stage = otTake(report, "clinicalStage"),
             status = otTake(report, "trialOverallStatus"), stop_reason = otTake(report, "trialWhyStopped"),
             quality_flags = drugText(flags),
             result_pmid = drugText(vapply(publications, "[[", character(1), "id")),
             nct = nct, trial_url = ifelse(is.na(nct), NA_character_, paste0("https://clinicaltrials.gov/study/", nct)))
}

drugMechanismRow <- function(hit = list(), id = NA_character_, drug_id = NA_character_) {
  data.frame(ensembl = id, drug_id = drug_id, action = otTake(hit, "actionType"),
             mechanism = otTake(hit, "mechanismOfAction"), mechanism_source = otTake(hit, "curation"),
             mechanism_refs = drugText(unlist(lapply(hit$references, "[[", "urls"))))
}

drugText <- function(values) {
  values <- unique(values[!is.na(values) & nzchar(values)])
  if (length(values)) paste(values, collapse = " | ") else NA_character_
}

drugDiseaseMatch <- function(disease, rows) {
  if (!nrow(rows)) return(logical())
  keep <- disMatchCode(disease, rows$disease_id)
  if (!is.null(keep)) return(keep)
  id <- sub("^([A-Z]+):", "\\1_", toupper(disease))
  if (grepl("^[A-Z]+_[0-9]+$", id)) return(rows$disease_id %in% id)
  key <- biosampleKey(disease)
  labels <- biosampleKey(rows$disease)
  reported <- biosampleKey(rows$reported_disease)
  exact <- labels %in% key | reported %in% key
  matches <- if (any(exact)) exact else grepl(key, labels, fixed = TRUE) | grepl(key, reported, fixed = TRUE)
  choices <- unique(ifelse(is.na(rows$disease_id), labels, rows$disease_id)[matches])
  if (length(choices) > 1L) {
    examples <- unique(paste0(rows$disease[matches], " (", rows$disease_id[matches], ")"))
    stop("The disease name matches multiple terms. Use a disease ID. ",
         paste(utils::head(examples, 6), collapse = ", "),
         ". Run genDrug(gene, output = 'choices') for the full list.", call. = FALSE)
  }
  matches
}

drugMaxStage <- function(stages, flags) {
  levels <- c("PRECLINICAL", "IND", "EARLY_PHASE_1", "PHASE_1", "PHASE_1_2", "PHASE_2",
              "PHASE_2_3", "PHASE_3", "PREAPPROVAL", "APPROVAL", "PHASE_4")
  rank <- match(stages[!grepl("PHASE_IV_NOT_APPROVED", flags, fixed = TRUE)], levels)
  if (all(is.na(rank))) return(NA_character_)
  levels[max(rank, na.rm = TRUE)]
}
