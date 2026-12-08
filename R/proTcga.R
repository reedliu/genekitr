proTcgaRna <- function(id, study) {
  if (length(study) != 1L) stop("Choose one TCGA study. Run listStudies() for the catalog.", call. = FALSE)
  study <- studyCodes(study)
  if (!isExprPortalStudy(study)) study <- tcgaStudyId(study)
  genes <- mutPortalGenes(id)
  base <- paste0("https://www.cbioportal.org/api/studies/", study)
  samples <- contextJson(paste0(base, "/samples"), c(projection = "DETAILED", pageSize = "10000"))
  fields <- c("sampleId", "patientId", "sampleType")
  if (!is.data.frame(samples) || !all(fields %in% names(samples)) ||
      anyNA(samples[fields]) || anyDuplicated(samples$sampleId) || nrow(samples) >= 10000L) {
    stop("cBioPortal returned incomplete sample identifiers.", call. = FALSE)
  }
  profile <- paste0(study, "_rna_seq_v2_mrna")
  values <- protValues(profile, profile, genes, samples)
  primary <- samples$sampleType %in% c("Primary Solid Tumor", "Primary Tumor")
  available <- primary & rowSums(is.finite(values)) > 0L
  patient <- samples$patientId
  repeated <- patient[available][duplicated(patient[available])]
  keep <- available & !patient %in% repeated
  data <- data.frame(sample = samples$sampleId[keep], patient = patient[keep], values[keep, , drop = FALSE])
  names(data)[-(1:2)] <- genes$hugoGeneSymbol
  attr(data, "provenance") <- list(source = "cBioPortal TCGA PanCancer Atlas", study = study,
    label = paste0("TCGA-", toupper(sub("_tcga_pan_can_atlas_2018$", "", study)), " | cBioPortal"),
    expression_profile = profile, unit = "Batch-normalized RSEM",
    primary_samples = sum(primary), repeated_patients_excluded = length(unique(repeated)),
    primary_samples_excluded = sum(primary & !keep),
    retrieved = format(Sys.time(), "%Y-%m-%d", tz = "UTC"))
  data
}

proNumericColumns <- function(data, columns) {
  if (!is.data.frame(data) || !is.character(columns)) {
    stop("Supply a data frame and the names of its numeric columns.", call. = FALSE)
  }
  numeric <- names(data)[vapply(data, function(x) {
    is.numeric(x) && !is.complex(x) && is.null(dim(x))
  }, logical(1L))]
  invalid <- setdiff(columns, numeric)
  if (length(invalid)) {
    stop("Unavailable or nonnumeric column(s): ", toString(invalid), ".",
         choiceExamples(numeric), " Run names(data) for all column names.", call. = FALSE)
  }
}
