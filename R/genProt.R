#' Retrieve protein abundance and matched RNA
#'
#' Query mass-spectrometry measurements from CPTAC and normal tissue atlases.
#' @param id One or more gene symbols. Normal queries also accept the source
#'   Ensembl gene ID (human) or protein accession (mouse). Omit for a normal
#'   tissue catalog.
#' @param study CPTAC cohort code: \code{"LUAD"} (default), \code{"LUSC"},
#'   or \code{"GBM"}. A corresponding full cBioPortal study ID also works.
#'   Use \code{"normal"} for tissue atlas measurements, the default for mouse.
#' @param rna Include same-sample RNA in CPTAC. Defaults to \code{TRUE} for CPTAC.
#' @param org Species, \code{"human"} or \code{"mouse"}.
#' @param tissue Optional tissue names for normal atlas queries. Matching ignores
#'   case and accepts unique partial names.
#' @return A data frame with one row per gene and study sample. The
#'   \code{protein} column gives the source log2 abundance ratio.
#'   When requested, \code{rna} gives expression on the cohort's published
#'   scale. Unavailable measurements are \code{NA}. The \code{provenance}
#'   attribute records the study, profiles, units and retrieval date.
#'   Normal queries give one row per tissue and reported identifier, with
#'   HPA intensity for human and log10 iBAQ for mouse. Mouse results preserve
#'   separate protein groups for a gene in \code{protein_id}.
#' @details Pairing uses exact sample and patient identifiers. Compare
#'   measurements within the same study and sample type. A protein ratio of
#'   zero is a measured value. For the number of measured pairs, use
#'   \code{table(x$gene, is.finite(x$protein) & is.finite(x$rna))}.
#' @seealso \code{\link{plotProt}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#genprot}{Online function guide}
#' @examples
#' \donttest{
#' x <- genProt(c("CD274", "B2M", "EGFR"), study = "LUAD")
#' plotProt(x)
#' genProt("MBP", study = "normal", tissue = "cerebral cortex")
#' genProt("Mbp", org = "mouse", tissue = c("cerebellum", "hippocampus"))
#' }
#' @export
genProt <- function(id = NULL, study = "LUAD", rna = TRUE, org = c("human", "mouse"),
                    tissue = NULL) {
  org <- match.arg(org)
  if (org == "mouse" && missing(study)) study <- "normal"
  cohorts <- c(LUAD = "luad_cptac_2020", LUSC = "lusc_cptac_2021", GBM = "gbm_cptac_2021")
  if (!is.character(study) || length(study) != 1L || is.na(study) || !is.null(dim(study))) {
    stop("Choose one CPTAC study: LUAD, LUSC or GBM.", call. = FALSE)
  }
  study <- trimws(study)
  if (!is.logical(rna) || length(rna) != 1L || is.na(rna) || !is.null(dim(rna))) {
    stop("Choose TRUE or FALSE for 'rna'.", call. = FALSE)
  }
  if (tolower(study) == "normal") {
    if (!missing(rna) && rna) stop("Same-sample RNA is available for CPTAC queries.", call. = FALSE)
    return(protNormal(id, org, tissue))
  }
  if (org == "mouse") stop("Use study = 'normal' for mouse tissue queries.", call. = FALSE)
  if (!is.null(tissue)) stop("Use 'tissue' with study = 'normal'.", call. = FALSE)
  code <- if (toupper(study) %in% names(cohorts)) toupper(study) else
    names(cohorts)[match(tolower(study), cohorts)]
  if (is.na(code)) stop("Choose 'normal' or one CPTAC study: LUAD, LUSC or GBM.", call. = FALSE)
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
