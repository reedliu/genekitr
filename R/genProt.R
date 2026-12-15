#' Retrieve protein abundance and matched RNA
#'
#' Query mass-spectrometry measurements from CPTAC and normal tissue atlases.
#' @param id One or more gene symbols. Normal queries also accept the source
#'   Ensembl gene ID (human) or protein accession (mouse). Omit for a normal
#'   tissue catalog.
#' @param study CPTAC cohort code: \code{"LUAD"} (default), \code{"LUSC"},
#'   or \code{"GBM"}. A corresponding full cBioPortal study ID also works.
#'   Use \code{listStudies(source = "cptac")} for cohort names and IDs.
#'   Use \code{"normal"} for tissue atlas measurements, the default for mouse.
#' @param rna Include same-sample RNA in CPTAC. Defaults to \code{TRUE} for CPTAC.
#' @param org Species, \code{"human"} or \code{"mouse"}.
#' @param tissue Optional tissue filter. Matching ignores case and accepts
#'   unique partial names.
#' @param condition Optional sample filter, using \code{"normal"},
#'   \code{"adjacent"}, \code{"tumor"} or \code{"disease"}. In CPTAC,
#'   disease selects tumor samples. Use \code{"normal"} alone to select the
#'   healthy tissue atlas.
#' @param output Use \code{"simple"} for abundance or \code{"contrast"}
#'   for published disease versus control estimates. Contrasts cover 11
#'   HPA cancer comparisons or the \code{"5xFAD"} mouse study.
#' @return A data frame with one row per gene and study sample. The
#'   \code{protein} column gives the source log2 abundance ratio.
#'   When requested, \code{rna} gives expression on the cohort's published
#'   scale. Unavailable measurements are \code{NA}. The \code{provenance}
#'   attribute records the study, profiles, units and retrieval date.
#'   Normal queries give one row per tissue and reported identifier, with
#'   HPA intensity for human and log10 iBAQ for mouse. Mouse results preserve
#'   separate protein groups for a gene in \code{protein_id}.
#'   Contrast tables give the source effect and adjusted P value.
#' @details Pairing uses exact sample and patient identifiers. Compare
#'   measurements within the same study and sample type. A protein ratio of
#'   zero is a measured value. For the number of measured pairs, use
#'   \code{table(x$gene, is.finite(x$protein) & is.finite(x$rna))}.
#' @seealso \code{\link{genStructure}()}, \code{\link{plotProt}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#genprot}{Online function guide}
#' @examples
#' listStudies(source = "cptac")
#' \donttest{
#' x <- genProt(c("CD274", "B2M", "EGFR"), study = "LUAD")
#' plotProt(x)
#' genProt("MBP", study = "normal", tissue = "cerebral cortex")
#' genProt("Mbp", org = "mouse", tissue = c("cerebellum", "hippocampus"))
#' }
#' @export
genProt <- function(id = NULL, study = "LUAD", rna = TRUE, org = c("human", "mouse"),
                    tissue = NULL, condition = NULL, output = c("simple", "contrast")) {
  org <- match.arg(org)
  condition <- biosampleConditions(condition)
  output <- match.arg(output)
  if (!is.logical(rna) || length(rna) != 1L || is.na(rna) || !is.null(dim(rna))) {
    stop("Choose TRUE or FALSE for 'rna'.", call. = FALSE)
  }
  if (output == "contrast") {
    if ((!missing(rna) && rna) || !is.null(condition)) {
      stop("Contrast results describe disease versus control. Use 'id', 'study' and 'tissue'.",
           call. = FALSE)
    }
    return(protContrast(id, if (missing(study)) NULL else study, org, tissue))
  }
  if (missing(study) && (org == "mouse" || identical(condition, "normal"))) study <- "normal"
  cohorts <- protCptacStudies
  if (!is.character(study) || length(study) != 1L || is.na(study) || !is.null(dim(study))) {
    stop("Choose one CPTAC study: LUAD, LUSC or GBM.", call. = FALSE)
  }
  study <- if (org == "human") studyCodes(study, "cptac") else trimws(study)
  if (tolower(study) == "normal") {
    if (!missing(rna) && rna) stop("Same-sample RNA is available for CPTAC queries.", call. = FALSE)
    if (length(setdiff(condition, "normal"))) {
      stop("Choose a disease study to query disease samples or contrasts.", call. = FALSE)
    }
    x <- protNormal(id, org, tissue)
    if (!is.null(condition) && !is.null(id)) x$condition <- rep("normal", nrow(x))
    return(x)
  }
  if (org == "mouse") stop("Use study = 'normal' for mouse tissue queries.", call. = FALSE)
  code <- study
  if (!is.null(tissue)) {
    if (!is.character(tissue) || !length(tissue) || anyNA(tissue) ||
        !is.null(dim(tissue)) || any(!nzchar(trimws(tissue)))) {
      stop("Supply one or more tissue names.", call. = FALSE)
    }
    organ <- if (code == "GBM") "brain" else "lung"
    biosampleMatch(tissue, organ, "CPTAC tissue", "listBiosamples(source = 'prot', condition = 'disease')")
  }
  study <- cohorts[[code]]
  genes <- mutPortalGenes(id)
  base <- "https://www.cbioportal.org/api/"
  samples <- contextJson(paste0(base, "studies/", study, "/samples"),
                         c(projection = "SUMMARY", pageSize = "10000"))
  fields <- c("sampleId", "patientId", "sampleType")
  if (!is.data.frame(samples) || !all(fields %in% names(samples)) || !nrow(samples) ||
      anyNA(samples[fields]) || anyDuplicated(samples$sampleId) || nrow(samples) >= 10000L) {
    stop("cBioPortal returned incomplete CPTAC sample information.", call. = FALSE)
  }
  protein_profile <- paste0(study, "_protein_quantification")
  protein_list <- paste0(study, if (code == "LUSC") "_protein" else "_protein_quantification")
  mrna_profile <- paste0(study, if (code == "LUSC") "_rna_seq_mrna" else "_mrna")
  rna_units <- c(LUAD = "log2 RPKM", LUSC = "gene-centered log2 UQ-normalized FPKM",
                 GBM = "gene-centered UQ-normalized FPKM")
  protein_unit <- "log2 protein abundance ratio"
  protein <- protValues(protein_profile, protein_list, genes, samples)
  result <- data.frame(gene = rep(genes$hugoGeneSymbol, each = nrow(samples)),
                       sample = samples$sampleId, patient = samples$patientId,
                       sample_type = samples$sampleType, protein = as.numeric(protein))
  if (rna) {
    expression <- protValues(mrna_profile, paste0(study, "_rna_seq_mrna"), genes, samples)
    result$rna <- as.numeric(expression)
  }
  if (!is.null(condition)) {
    result$condition <- biosampleTumorCondition(result$sample_type)
    selected <- biosampleConditionKeep(result$condition, condition)
    if (!any(selected)) message("No samples for this condition in the selected CPTAC source.")
    result <- result[selected, , drop = FALSE]
    rownames(result) <- NULL
  }
  if (!is.null(tissue)) result$tissue <- rep(organ, nrow(result))
  attr(result, "provenance") <- list(
    source = "cBioPortal CPTAC", study = study, cohort = code,
    protein_profile = protein_profile, protein_unit = protein_unit,
    rna_profile = if (rna) mrna_profile, rna_unit = if (rna) rna_units[[code]],
    retrieved = format(Sys.time(), "%Y-%m-%d", tz = "UTC")
  )
  message("CPTAC ", code, " | protein: ", protein_unit,
          if (rna) paste0(" | RNA: ", rna_units[[code]]))
  result
}

protValues <- function(profile, sample_list, genes, samples) {
  rows <- mutPortalRows(paste0("molecular-profiles/", profile, "/molecular-data/fetch"),
                        sample_list, genes$entrezGeneId, c(projection = "DETAILED"))
  result <- matrix(NA_real_, nrow(samples), nrow(genes))
  if (!nrow(rows)) return(result)
  fields <- c("sampleId", "patientId", "entrezGeneId", "molecularProfileId", "value")
  if (!all(fields %in% names(rows)) || anyNA(rows[setdiff(fields, "value")]) ||
      !is.numeric(rows$value) || any(is.infinite(rows$value))) {
    stop("cBioPortal returned invalid CPTAC measurements for ", profile, ".", call. = FALSE)
  }
  sample <- match(rows$sampleId, samples$sampleId)
  gene <- match(rows$entrezGeneId, genes$entrezGeneId)
  if (anyNA(sample) || anyNA(gene) || any(rows$patientId != samples$patientId[sample]) ||
      any(rows$molecularProfileId != profile) || anyDuplicated(rows[c("sampleId", "entrezGeneId")])) {
    stop("CPTAC measurements do not match the requested samples and genes.", call. = FALSE)
  }
  result[cbind(sample, gene)] <- rows$value
  result
}

protCptacStudies <- c(LUAD = "luad_cptac_2020", LUSC = "lusc_cptac_2021", GBM = "gbm_cptac_2021")
