#' Find somatic mutations in TCGA cohorts
#'
#' Query cBioPortal PanCancer Atlas mutation profiles and match RNA expression,
#' DNA methylation and gene-level copy number by sample.
#' @param id One or more official human gene symbols.
#' @param study TCGA cancer code, such as \code{"SKCM"} or \code{"LUAD"},
#'   or the corresponding cBioPortal PanCancer Atlas study ID. Defaults to SKCM.
#'   Use \code{listStudies()} for cancer names and codes.
#' @param output Use \code{"simple"} for mutation frequencies,
#'   \code{"full"} for individual variant records or \code{"samples"} for
#'   sample-level mutation status. Supplying \code{expr}, \code{meth} or \code{cna} defaults to
#'   \code{"samples"}. Use \code{"probes"} to find HM450 probes by gene.
#' @param expr Optional gene symbols for same-sample RNA expression.
#' @param meth Optional HM450 probe IDs such as \code{"cg02823866"} for
#'   same-sample DNA methylation.
#' @param cna Optional gene symbols for same-sample GISTIC copy-number calls.
#' @param classify Add a sample-level `consequence` group to sample output.
#'   Groups indicate stop-gain or splice-site present, frameshift present,
#'   missense only, or other or mixed variants. Groups describe reported
#'   variants and do not assign functional effects.
#' @return A data frame. The simple table counts samples with a reported
#'   mutation among samples marked as profiled. Full output includes protein
#'   changes, variant classes, alleles and the source assembly. Sample output
#'   distinguishes \code{mutation_reported}, \code{no_mutation_reported}
#'   and \code{not_profiled}. Each RNA column is named \code{expression_GENE}
#'   and uses the source batch-normalized RSEM values. Missing RNA is \code{NA}.
#'   Each HM450 column is named \code{methylation_PROBE} and gives the source
#'   beta value from 0 to 1. Missing probe measurements are \code{NA}.
#'   Each GISTIC column is named \code{cna_GENE}. Values from -2 to 2 denote
#'   deep deletion, shallow deletion, neutral call, gain and amplification.
#'   Missing copy-number calls are \code{NA}.
#'   Probe output gives the probe, transcript and region annotation.
#'   For each sample type, \code{total} counts study samples,
#'   \code{methylation_n} counts samples with a beta value and \code{paired_n}
#'   counts samples with both that probe and the queried gene's RNA.
#' @details Use TCGA PanCancer Atlas whole-exome profiles. The denominator is
#'   the study's sample-level mutation profiling status. Locus-level coverage
#'   and functional impact require separate evidence. The sample table retains
#'   patient ID and sample type for cohort comparisons.
#'   HM450 profiles contain a subset of probes selected by the data provider.
#'   Check probe annotation and sample type before comparing methylation with RNA.
#'   Probe coverage is calculated before variant filtering. Pick a probe for
#'   its location and coverage, then pass it to \code{meth} in a sample query.
#' @seealso \code{\link{genMutEffect}()}, \code{\link{plotMut}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#genmut}{Online function guide}
#' @examples
#' \donttest{
#' genMut(c("JAK1", "JAK2", "B2M"))
#' genMut("JAK1", expr = "CD274")
#' genMut("JAK1", expr = "CD274", meth = "cg02823866")
#' genMut("JAK1", expr = "CD274", meth = "cg02823866", cna = "CD274")
#' genMut("CD274", study = "SKCM", output = "probes")
#' }
#' @export
genMut <- function(id, study = "SKCM", output = c("simple", "full", "samples", "probes"), expr = NULL,
                   meth = NULL, cna = NULL, classify = FALSE) {
  if (!is.character(study) || length(study) != 1L || is.na(study) || !is.null(dim(study))) {
    stop("Supply one TCGA cancer code or PanCancer Atlas study ID.", call. = FALSE)
  }
  study <- studyCodes(study)
  if (!isExprPortalStudy(study)) study <- tcgaStudyId(study)
  if (!is.logical(classify) || length(classify) != 1L || is.na(classify)) {
    stop("'classify' must be TRUE or FALSE.", call. = FALSE)
  }
  add_measurements <- !is.null(expr) || !is.null(meth) || !is.null(cna) || classify
  if (missing(output) && add_measurements) output <- "samples"
  output <- match.arg(output)
  if (output == "probes") {
    if (add_measurements) {
      stop("Use only 'id' and 'study' to look up probes. Use the selected probe with 'meth' in a sample query.",
           call. = FALSE)
    }
    return(mutProbeCoverage(id, study))
  }
  if (!is.null(expr) && output != "samples") stop("Use 'samples' to add RNA expression.", call. = FALSE)
  if (!is.null(meth) && output != "samples") stop("Use 'samples' to add DNA methylation.", call. = FALSE)
  if (!is.null(cna) && output != "samples") stop("Use 'samples' to add copy-number calls.", call. = FALSE)
  if (classify && output != "samples") stop("Use 'samples' to classify variants.", call. = FALSE)
  if (!is.null(meth)) meth <- mutMethylationProbes(meth)
  genes <- mutPortalGenes(id)
  expression_genes <- if (!is.null(expr)) mutPortalGenes(expr)
  copy_genes <- if (!is.null(cna)) mutPortalGenes(cna)

  get <- function(path, query = NULL) contextJson(paste0("https://www.cbioportal.org/api/", path), query)
  mutation_profile <- paste0(study, "_mutations")
  path <- paste0("molecular-profiles/", mutation_profile)
  profile <- get(path)
  if (!identical(profile$molecularAlterationType, "MUTATION_EXTENDED") ||
      !identical(profile$studyId, study) ||
      !isTRUE(grepl("whole[- ]exome", profile$description, ignore.case = TRUE))) {
    stop("The study has no supported whole-exome mutation profile.", call. = FALSE)
  }
  sample_list <- paste0(study, "_all")
  samples <- get(paste0("studies/", study, "/samples"), c(projection = "SUMMARY", pageSize = "10000"))
  coverage <- exprPortalPost(paste0(path, "/gene-panel-data/fetch"), list(sampleListId = sample_list))
  if (!is.data.frame(samples) || !all(c("sampleId", "patientId", "sampleType") %in% names(samples)) ||
      !nrow(samples) || anyNA(samples$sampleId) || anyDuplicated(samples$sampleId) ||
      !is.data.frame(coverage) || !all(c("sampleId", "profiled") %in% names(coverage)) ||
      anyDuplicated(coverage$sampleId) || !setequal(samples$sampleId, coverage$sampleId) ||
      !is.logical(coverage$profiled) || anyNA(coverage$profiled)) {
    stop("cBioPortal returned incomplete mutation profiling information.", call. = FALSE)
  }
  if (any(!is.na(coverage$genePanelId) & nzchar(coverage$genePanelId))) {
    stop("This study requires gene-specific panel coverage. Use a whole-exome TCGA profile.", call. = FALSE)
  }
  profiled <- coverage$profiled[match(samples$sampleId, coverage$sampleId)]
  mutations <- mutPortalRows(paste0(path, "/mutations/fetch"), sample_list, genes$entrezGeneId,
                            c(projection = "DETAILED"))
  if (NROW(mutations) && (!all(c("entrezGeneId", "sampleId") %in% names(mutations)) ||
      any(!mutations$entrezGeneId %in% genes$entrezGeneId) ||
      any(!mutations$sampleId %in% samples$sampleId[profiled]))) {
    stop("cBioPortal returned mutation records outside the requested profiled samples.", call. = FALSE)
  }

  if (output == "full") {
    result <- mutVariantTable(mutations, genes, samples)
  } else {
    pairs <- lapply(seq_len(nrow(genes)), function(i) {
      records <- which(mutations[["entrezGeneId"]] == genes$entrezGeneId[i])
      hits <- unique(mutations[["sampleId"]][records])
      mutated <- samples$sampleId %in% hits
      gene <- genes$hugoGeneSymbol[i]
      if (output == "simple") {
        return(data.frame(gene = gene, mutated_samples = sum(mutated), profiled_samples = sum(profiled),
                          fraction = if (any(profiled)) sum(mutated) / sum(profiled) else NA_real_))
      }
      status <- ifelse(mutated, "mutation_reported", ifelse(profiled, "no_mutation_reported", "not_profiled"))
      rows <- data.frame(gene = gene, sample = samples$sampleId, patient = samples$patientId,
                         sample_type = samples$sampleType, status = status)
      if (classify) {
        rows$consequence <- mutConsequence(rows$sample, status, mutations[records, , drop = FALSE])
      }
      rows
    })
    result <- dplyr::bind_rows(pairs)
  }
  provenance <- list(source = "cBioPortal TCGA PanCancer Atlas", study = study,
                     mutation_profile = mutation_profile, study_import = profile[["study"]]$importDate,
                     retrieved = format(Sys.time(), "%Y-%m-%d", tz = "UTC"))
  if (!is.null(expression_genes)) {
    rna <- paste0(study, "_rna_seq_v2_mrna")
    result <- mutAddExpression(result, expression_genes, rna, samples)
    provenance$expression_profile <- rna
    provenance$expression_unit <- "Batch-normalized RSEM"
  }
  if (!is.null(meth)) {
    profile_id <- paste0(study, "_methylation_hm450")
    result <- mutAddMethylation(result, meth, study, profile_id, samples, get)
    provenance$methylation_profile <- profile_id
    provenance$methylation_unit <- "HM450 beta value (0\u20131)"
  }
  if (!is.null(copy_genes)) {
    gistic <- paste0(study, "_gistic")
    profile <- get(paste0("molecular-profiles/", gistic))
    if (!identical(profile$studyId, study) || !identical(profile$molecularProfileId, gistic) ||
        !identical(profile$molecularAlterationType, "COPY_NUMBER_ALTERATION") ||
        !identical(profile$datatype, "DISCRETE")) {
      stop("The study has no supported GISTIC copy-number profile.", call. = FALSE)
    }
    result <- mutAddGeneValues(result, copy_genes, gistic, samples, paste0(study, "_cna"), "cna_")
    provenance$cna_profile <- gistic
  }
  attr(result, "provenance") <- provenance
  result
}

mutConsequence <- function(samples, status, mutations) {
  result <- ifelse(status == "no_mutation_reported", "no_mutation_reported", NA_character_)
  if (!nrow(mutations)) return(result)
  types <- mutations[["mutationType"]] %||% rep(NA_character_, nrow(mutations))
  groups <- vapply(split(types, mutations$sampleId), function(types) {
    if (any(types %in% c("Nonsense_Mutation", "Splice_Site"))) return("stop_splice")
    if (any(types %in% c("Frame_Shift_Del", "Frame_Shift_Ins"))) return("frameshift")
    if (all(types %in% "Missense_Mutation")) return("missense_only")
    "other_or_mixed"
  }, character(1L))
  mutated <- status == "mutation_reported"
  result[mutated] <- unname(groups[samples[mutated]])
  result
}

mutPortalGenes <- function(id) {
  if (!is.character(id) || !length(id) || !is.null(dim(id)) || anyNA(id) || any(!nzchar(trimws(id)))) {
    stop("Supply one or more official human gene symbols.", call. = FALSE)
  }
  symbols <- unique(toupper(trimws(id)))
  # cBioPortal expects a JSON array even for one gene.
  genes <- exprPortalPost("genes/fetch", I(symbols), c(geneIdType = "HUGO_GENE_SYMBOL"))
  index <- match(symbols, toupper(genes$hugoGeneSymbol))
  if (anyNA(index)) stop("Unknown cBioPortal gene symbol: ", toString(symbols[is.na(index)]), ".", call. = FALSE)
  genes[index, , drop = FALSE]
}

mutPortalRows <- function(path, sample_list, genes, query = NULL) {
  batches <- split(genes, (seq_along(genes) - 1L) %/% 25L)
  dplyr::bind_rows(lapply(batches, function(batch) {
    rows <- exprPortalPost(path, list(sampleListId = sample_list, entrezGeneIds = I(batch)), query)
    if (is.null(rows) || (length(rows) && !is.data.frame(rows))) {
      stop("cBioPortal did not return the requested molecular profile.", call. = FALSE)
    }
    rows
  }))
}

mutVariantTable <- function(mutations, genes, samples) {
  fields <- c(chromosome = "chr", start = "startPosition", end = "endPosition",
              ref = "referenceAllele", alt = "variantAllele", protein = "proteinChange",
              consequence = "mutationType", build = "ncbiBuild")
  gene <- match(mutations[["entrezGeneId"]], genes$entrezGeneId)
  sample <- match(mutations[["sampleId"]], samples$sampleId)
  result <- data.frame(gene = genes$hugoGeneSymbol[gene], sample = samples$sampleId[sample],
                       patient = samples$patientId[sample], sample_type = samples$sampleType[sample])
  for (field in names(fields)) result[[field]] <- mutations[[fields[[field]]]] %||% rep(NA, nrow(result))
  result
}

mutAddExpression <- function(result, genes, profile, samples) {
  mutAddGeneValues(result, genes, profile, samples, profile, "expression_")
}

mutAddGeneValues <- function(result, genes, profile, samples, sample_list, prefix) {
  datatype <- if (prefix == "cna_") "GISTIC copy-number" else "RNA"
  rows <- mutPortalRows(paste0("molecular-profiles/", profile, "/molecular-data/fetch"),
                        sample_list, genes$entrezGeneId)
  if (NROW(rows) && (!all(c("sampleId", "patientId", "entrezGeneId", "value") %in% names(rows)) ||
      any(!rows$sampleId %in% samples$sampleId) || any(!rows$entrezGeneId %in% genes$entrezGeneId) ||
      any(rows$patientId != samples$patientId[match(rows$sampleId, samples$sampleId)], na.rm = TRUE) ||
      anyDuplicated(rows[c("sampleId", "entrezGeneId")]))) {
    stop("cBioPortal ", datatype, " data do not match the requested study and sample identifiers.",
         call. = FALSE)
  }
  if (prefix == "cna_" && NROW(rows) &&
      (anyNA(rows$patientId) ||
       !is.numeric(rows$value) || any(!is.na(rows$value) & !rows$value %in% (-2:2)))) {
    stop("cBioPortal returned invalid GISTIC copy-number calls.", call. = FALSE)
  }
  for (i in seq_len(nrow(genes))) {
    selected <- which(rows[["entrezGeneId"]] == genes$entrezGeneId[i])
    column <- paste0(prefix, genes$hugoGeneSymbol[i])
    result[[column]] <- (rows[["value"]] %||% NA_real_)[selected[match(result$sample, rows[["sampleId"]][selected])]]
  }
  result
}

mutMethylationProbes <- function(meth) {
  if (!is.character(meth) || !length(meth) || !is.null(dim(meth)) || anyNA(meth)) {
    stop("Supply one or more HM450 probe IDs, such as 'cg02823866'.", call. = FALSE)
  }
  probes <- unique(tolower(trimws(meth)))
  if (any(!grepl("^cg[0-9]{8}$", probes))) {
    stop("Supply one or more HM450 probe IDs, such as 'cg02823866'.", call. = FALSE)
  }
  probes
}

mutAddMethylation <- function(result, probes, study, profile_id, samples, get) {
  mutMethylationProfile(study, profile_id, get)
  for (probe in probes) {
    path <- paste0("generic-assay-data/", profile_id, "/generic-assay/", probe)
    rows <- get(path, c(projection = "DETAILED", pageSize = as.character(nrow(samples) + 1L)))
    column <- paste0("methylation_", probe)
    values <- mutMethylationValues(rows, probe, study, profile_id, samples)
    if (!NROW(rows)) message("No HM450 measurements for ", probe, " in this study.")
    result[[column]] <- unname(values[match(result$sample, samples$sampleId), 1L])
  }
  result
}

mutMethylationProfile <- function(study, profile_id, get) {
  profile <- get(paste0("molecular-profiles/", profile_id))
  if (!identical(profile$studyId, study) || !identical(profile$molecularProfileId, profile_id) ||
      !identical(profile$genericAssayType, "METHYLATION") || !identical(profile$patientLevel, FALSE)) {
    stop("The study has no supported sample-level HM450 methylation profile.", call. = FALSE)
  }
  profile
}

mutMethylationValues <- function(rows, probes, study, profile_id, samples) {
  values <- matrix(NA_real_, nrow = nrow(samples), ncol = length(probes),
                   dimnames = list(NULL, probes))
  if (!NROW(rows)) return(values)
  fields <- c("sampleId", "patientId", "studyId", "molecularProfileId", "genericAssayStableId",
              "patientLevel", "value")
  if (!is.data.frame(rows) || !all(fields %in% names(rows))) {
    stop("cBioPortal returned incomplete HM450 data.", call. = FALSE)
  }
  sample_index <- match(rows$sampleId, samples$sampleId)
  probe_index <- match(rows$genericAssayStableId, probes)
  expected <- samples$patientId[sample_index]
  beta <- suppressWarnings(as.numeric(rows$value))
  measured <- beta[!is.na(rows$value)]
  if (anyNA(sample_index) || anyNA(probe_index) || anyNA(rows[setdiff(fields, "value")]) ||
      anyNA(expected) || anyDuplicated(rows[c("sampleId", "genericAssayStableId")]) ||
      any(rows$patientId != expected) || !is.logical(rows$patientLevel) ||
      any(rows$studyId != study | rows$molecularProfileId != profile_id | rows$patientLevel) ||
      any(!is.finite(measured)) || any(measured < 0 | measured > 1)) {
    stop("cBioPortal HM450 data do not match the requested probe and sample identifiers.",
         call. = FALSE)
  }
  values[cbind(sample_index, probe_index)] <- beta
  values
}

mutProbeCoverage <- function(id, study) {
  genes <- mutPortalGenes(id)
  get <- function(path, query = NULL) contextJson(paste0("https://www.cbioportal.org/api/", path), query)
  profile_id <- paste0(study, "_methylation_hm450")
  profile <- mutMethylationProfile(study, profile_id, get)
  catalog <- dplyr::bind_rows(lapply(genes$hugoGeneSymbol, mutProbeCatalog, profile_id = profile_id))
  coverage <- data.frame(gene = character(), probe = character(), transcript = character(),
                         region = character(), sample_type = character(), total = integer(),
                         methylation_n = integer(), paired_n = integer())
  if (nrow(catalog)) {
    samples <- get(paste0("studies/", study, "/samples"), c(projection = "SUMMARY", pageSize = "10000"))
    fields <- c("sampleId", "patientId", "sampleType")
    if (!is.data.frame(samples) || !all(fields %in% names(samples)) ||
        !nrow(samples) || nrow(samples) >= 10000L || anyNA(samples[fields]) ||
        anyDuplicated(samples$sampleId)) {
      stop("cBioPortal returned incomplete sample identifiers.", call. = FALSE)
    }
    rna_profile <- paste0(study, "_rna_seq_v2_mrna")
    rna <- protValues(rna_profile, rna_profile, genes, samples)
    colnames(rna) <- genes$hugoGeneSymbol
    probes <- unique(catalog$probe)
    batches <- split(probes, (seq_along(probes) - 1L) %/% 25L)
    beta <- do.call(cbind, lapply(batches, function(batch) {
      rows <- exprPortalPost(paste0("generic_assay_data/", profile_id, "/fetch"),
                            list(sampleListId = paste0(study, "_all"), genericAssayStableIds = I(batch)),
                            c(projection = "DETAILED", pageNumber = "0",
                              pageSize = as.character(nrow(samples) * length(batch) + 1L)))
      if (is.null(rows)) stop("cBioPortal did not return the requested HM450 measurements.", call. = FALSE)
      mutMethylationValues(rows, batch, study, profile_id, samples)
    }))
    groups <- split(seq_len(nrow(samples)), samples$sampleType)
    coverage <- dplyr::bind_rows(lapply(seq_len(nrow(catalog)), function(i) {
      row <- catalog[i, ]
      methylation <- is.finite(beta[, row$probe])
      paired <- methylation & is.finite(rna[, row$gene])
      data.frame(row, sample_type = names(groups), total = lengths(groups),
                 methylation_n = vapply(groups, function(index) sum(methylation[index]), integer(1L)),
                 paired_n = vapply(groups, function(index) sum(paired[index]), integer(1L)),
                 row.names = NULL)
    }))
  }
  attr(coverage, "provenance") <- list(source = "cBioPortal TCGA PanCancer Atlas", study = study,
    methylation_profile = profile_id, expression_profile = paste0(study, "_rna_seq_v2_mrna"),
    selection = profile$description, study_import = profile[["study"]]$importDate,
    retrieved = format(Sys.time(), "%Y-%m-%d", tz = "UTC"))
  coverage
}

mutProbeCatalog <- function(gene, profile_id) {
  page <- 0L
  page_size <- 100L
  pages <- list()
  repeat {
    rows <- exprPortalPost("generic-assay-meta/fetch", list(molecularProfileIds = I(profile_id)),
                           c(searchTerm = gene, projection = "DETAILED", pageSize = as.character(page_size),
                             pageNumber = as.character(page)))
    if (is.null(rows) || (length(rows) && !is.data.frame(rows))) {
      stop("cBioPortal did not return the requested HM450 probe annotations.", call. = FALSE)
    }
    if (!nrow(as.data.frame(rows))) break
    meta <- rows$genericEntityMetaProperties
    if (!is.data.frame(meta) || !all(c("NAME", "stableId") %in% c(names(meta), names(rows))) ||
        anyNA(rows$stableId) || anyDuplicated(rows$stableId) ||
        any(rows$stableId %in% unlist(lapply(pages, "[[", "stableId"), use.names = FALSE))) {
      stop("cBioPortal returned incomplete or duplicate HM450 probe annotations.", call. = FALSE)
    }
    pages[[length(pages) + 1L]] <- rows
    if (nrow(rows) < page_size) break
    page <- page + 1L
  }
  hits <- lapply(pages, function(rows) {
    meta <- rows$genericEntityMetaProperties
    # A probe can be annotated to several genes, as in "ELOVL2;ELOVL2-AS1".
    named <- vapply(strsplit(toupper(meta$NAME), ";", fixed = TRUE), function(n) gene %in% trimws(n), logical(1))
    keep <- !is.na(meta$NAME) & named & grepl("^cg[0-9]{8}$", rows$stableId)
    missing <- rep(NA_character_, nrow(rows))
    data.frame(gene = rep(gene, sum(keep)), probe = rows$stableId[keep],
      transcript = (meta$TRANSCRIPT_ID %||% missing)[keep],
      region = (meta$DESCRIPTION %||% missing)[keep])
  })
  dplyr::bind_rows(hits)
}
