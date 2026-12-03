exprToilHost <- "https://toil.xenahubs.net"
exprToilDataset <- "TcgaTargetGtex_rsem_gene_tpm"
exprToilUnit <- "log2(TPM + 0.001)"
exprToilPhenotype <- paste0(exprToilHost, "/download/TcgaTargetGTEX_phenotype.txt.gz")
exprToilGeneMap <- paste0(exprToilHost, "/download/probeMap%2Fgencode.v23.annotation.gene.probemap")

exprToilDiseases <- c(
  ACC = "Adrenocortical Cancer", BLCA = "Bladder Urothelial Carcinoma",
  BRCA = "Breast Invasive Carcinoma", CESC = "Cervical & Endocervical Cancer",
  CHOL = "Cholangiocarcinoma", COAD = "Colon Adenocarcinoma",
  DLBC = "Diffuse Large B-Cell Lymphoma", ESCA = "Esophageal Carcinoma",
  GBM = "Glioblastoma Multiforme", HNSC = "Head & Neck Squamous Cell Carcinoma",
  KICH = "Kidney Chromophobe", KIRC = "Kidney Clear Cell Carcinoma",
  KIRP = "Kidney Papillary Cell Carcinoma", LAML = "Acute Myeloid Leukemia",
  LGG = "Brain Lower Grade Glioma", LIHC = "Liver Hepatocellular Carcinoma",
  LUAD = "Lung Adenocarcinoma", LUSC = "Lung Squamous Cell Carcinoma",
  MESO = "Mesothelioma", OV = "Ovarian Serous Cystadenocarcinoma",
  PAAD = "Pancreatic Adenocarcinoma", PCPG = "Pheochromocytoma & Paraganglioma",
  PRAD = "Prostate Adenocarcinoma", READ = "Rectum Adenocarcinoma", SARC = "Sarcoma",
  SKCM = "Skin Cutaneous Melanoma", STAD = "Stomach Adenocarcinoma",
  TGCT = "Testicular Germ Cell Tumor", THCA = "Thyroid Carcinoma", THYM = "Thymoma",
  UCEC = "Uterine Corpus Endometrioid Carcinoma", UCS = "Uterine Carcinosarcoma",
  UVM = "Uveal Melanoma"
)

# Use explicit anatomical references. A missing entry means the default
# analysis has no sufficiently specific GTEx tissue match.
exprToilTissues <- c(
  ACC = "Adrenal Gland", BLCA = "Bladder", BRCA = "Breast - Mammary Tissue",
  GBM = "Brain - Cortex", KIRC = "Kidney - Cortex", KIRP = "Kidney - Cortex",
  LGG = "Brain - Cortex", LIHC = "Liver", LUAD = "Lung", LUSC = "Lung",
  OV = "Ovary", PAAD = "Pancreas", PRAD = "Prostate", STAD = "Stomach",
  TGCT = "Testis", THCA = "Thyroid"
)

exprToilSource <- function(study) {
  data.frame(atlas = "toil", release = "UCSC Xena Toil RSEM gene TPM (2016-09-03)",
             unit = exprToilUnit,
             url = contextQueryURL("https://xenabrowser.net/datapages/",
                                   c(dataset = exprToilDataset, host = exprToilHost)),
             dataset = exprToilDataset, annotation_url = exprToilGeneMap,
             sample_metadata_url = exprToilPhenotype,
             study = if (is.null(study)) "All available cancer types" else toString(toupper(study)))
}

exprToilSamples <- local({
  cache <- NULL
  function() {
    if (!is.null(cache)) return(cache)
    table <- utils::read.delim(exprArchive("toil_phenotype"), check.names = FALSE, quote = "")
    fields <- c("sample", "primary disease or tissue", "_sample_type", "_study")
    if (!all(fields %in% names(table)) || anyDuplicated(table$sample)) {
      stop("The Toil phenotype table is missing unique sample annotations.", call. = FALSE)
    }
    samples <- exprXenaSampleIds(exprToilDataset, exprToilHost)
    table <- table[match(samples, table$sample), fields, drop = FALSE]
    label <- table[["primary disease or tissue"]]
    kind <- table[["_sample_type"]]
    project <- toupper(table[["_study"]])
    tcga <- project %in% "TCGA" & grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-", samples)
    gtex <- project %in% "GTEX" & kind %in% "Normal Tissue" & grepl("^GTEX-[^-]+-", samples)
    keep <- tcga | gtex
    cancer <- names(exprToilDiseases)[match(label, exprToilDiseases)]
    cache <<- data.frame(sample_id = samples[keep], cancer = ifelse(tcga[keep], cancer[keep], NA_character_),
                         tissue = ifelse(gtex[keep], label[keep], NA_character_), sample_type = kind[keep],
                         cohort = ifelse(tcga[keep], "TCGA", "GTEx"),
                         donor = sub("^((TCGA-[^-]+-[^-]+|GTEX-[^-]+))-.*$", "\\1", samples[keep]))
    cache
  }
})

exprToilGenes <- function(ids) {
  map <- utils::read.delim(exprArchive("toil_genes"), check.names = FALSE, quote = "")
  if (!all(c("id", "gene") %in% names(map))) {
    stop("The Toil gene annotation fields have changed.", call. = FALSE)
  }
  # The probemap includes genes absent from this particular expression matrix.
  query <- '(fn [dataset] (map :name
    (query {:select [:field.name] :from [:field]
            :join [:dataset [:= :dataset.id :field.dataset_id]]
            :where [:= :dataset.name dataset]})))'
  probes <- exprXenaRequest(query, exprToilDataset, host = exprToilHost)
  if (!is.character(probes) || !length(probes)) {
    stop("The Toil gene fields are unavailable.", call. = FALSE)
  }
  map <- unique(map[map$id %in% probes, c("id", "gene"), drop = FALSE])
  hits <- exprMatches(ids, map$id, map$gene)
  rows <- vapply(hits, function(hit) if (length(hit) == 1L) hit else NA_integer_, integer(1L))
  map[rows, , drop = FALSE]
}

exprToilScope <- function(study) {
  samples <- exprToilSamples()
  available <- sort(unique(samples$cancer[!is.na(samples$cancer)]))
  cancers <- if (is.null(study)) available else unique(toupper(study))
  absent <- setdiff(cancers, available)
  if (length(absent)) stop("Cancer codes absent from Toil: ", toString(absent), ".", call. = FALSE)
  tissues <- unname(exprToilTissues[cancers])
  list(cancers = cancers, samples = samples[samples$cancer %in% cancers |
    (!is.na(samples$tissue) & samples$tissue %in% tissues), , drop = FALSE])
}

exprToilApply <- function(ids, sample_ids, summarize) {
  mapped <- exprToilGenes(ids)
  probes <- unique(mapped$id[!is.na(mapped$id)])
  batches <- split(probes, (seq_along(probes) - 1L) %/% 12L)
  results <- lapply(batches, function(batch) {
    values <- exprXenaFetch(exprToilDataset, sample_ids, batch, host = exprToilHost)
    lapply(which(mapped$id %in% batch), function(i) {
      expression <- suppressWarnings(as.numeric(values[[match(mapped$id[i], batch)]]))
      summarize(i, mapped$gene[i], expression)
    })
  })
  do.call(c, results)
}

exprToilMedians <- function(ids, study) {
  empty <- data.frame(gene = character(), cancer = character(), tumor = numeric(),
                      tcga_normal = numeric(), gtex_normal = numeric())
  requested <- which(!is.na(ids) & nzchar(ids))
  if (!length(requested)) return(empty)

  scope <- exprToilScope(study)
  samples <- scope$samples
  eligible <- samples$sample_type %in% c("Primary Tumor", "Solid Tissue Normal", "Normal Tissue") &
    !is.na(samples$donor) & nzchar(samples$donor)
  samples <- samples[eligible, , drop = FALSE]
  if (!nrow(samples)) return(empty)
  tissues <- unname(exprToilTissues[scope$cancers])
  tumors <- which(samples$sample_type == "Primary Tumor")
  normals <- which(samples$sample_type == "Solid Tissue Normal")
  gtex <- which(samples$sample_type == "Normal Tissue")
  tumors <- split(tumors, samples$cancer[tumors])
  normals <- split(normals, samples$cancer[normals])
  gtex <- split(gtex, samples$tissue[gtex])
  profiles <- exprToilApply(ids, samples$sample_id, function(i, gene, expression) {
    medians <- function(groups, labels) {
      vapply(labels, function(label) {
        rows <- groups[[label]]
        rows <- rows[is.finite(expression[rows])]
        stats::median(exprDonorMedians(expression, samples$donor, rows))
      }, numeric(1L), USE.NAMES = FALSE)
    }
    data.frame(input_row = i, gene = gene, cancer = scope$cancers,
               tumor = medians(tumors, scope$cancers),
               tcga_normal = medians(normals, scope$cancers),
               gtex_normal = medians(gtex, tissues))
  })
  table <- dplyr::bind_rows(profiles)
  missing <- setdiff(requested, table$input_row)
  if (length(missing)) message("No Toil expression profile found for ", toString(unique(ids[missing])), ".")
  if (!nrow(table)) return(empty)
  table[order(table$input_row), names(empty), drop = FALSE]
}

exprToil <- function(ids, study) {
  scope <- exprToilScope(study)
  samples <- scope$samples
  cancers <- scope$cancers
  group <- ifelse(samples$cohort == "TCGA", samples$cancer, samples$tissue)
  results <- exprToilApply(ids, samples$sample_id, function(i, gene, expression) {
    summary <- exprSummary(expression, group, samples$donor, i, ids[i], gene, exprToilUnit,
                           sample_types = samples$sample_type)
    if (nrow(summary)) summary$cohort <- ifelse(summary$group %in% cancers, "TCGA", "GTEx")
    contrast <- exprXenaContrast(expression, samples, i, ids[i], gene, summary,
                                 unit = exprToilUnit, cancers = cancers)
    list(data = summary, contrast = exprToilContrast(contrast, expression, samples))
  })
  data <- dplyr::bind_rows(lapply(results, "[[", "data"))
  contrast <- dplyr::bind_rows(lapply(results, "[[", "contrast"))
  if (nrow(data)) data <- data[order(data$input_row), , drop = FALSE]
  if (nrow(contrast)) contrast <- contrast[order(contrast$input_row), , drop = FALSE]
  list(data = data, contrast = contrast)
}

exprToilContrast <- function(contrast, expression, samples) {
  if (!nrow(contrast)) return(contrast)
  contrast$gtex_tissue <- unname(exprToilTissues[contrast$cancer])
  gtex <- which(is.finite(expression) & samples$cohort == "GTEx")
  by_tissue <- split(gtex, samples$tissue[gtex])
  normals <- lapply(contrast$gtex_tissue, function(tissue) {
    exprDonorMedians(expression, samples$donor, by_tissue[[tissue]])
  })
  contrast$gtex_donors <- lengths(normals)
  contrast$gtex_median <- vapply(normals, stats::median, numeric(1L))
  contrast$gtex_delta <- contrast$tumor_median - contrast$gtex_median
  contrast$gtex_status <- dplyr::case_when(
    is.na(contrast$gtex_tissue) ~ "no_gtex_tissue",
    contrast$gtex_donors == 0L ~ "no_gtex_samples",
    contrast$tumor_donors == 0L ~ "no_primary_tumor",
    pmin(contrast$gtex_donors, contrast$tumor_donors) < 10L ~ "few_donors",
    TRUE ~ "available"
  )
  deltas <- as.matrix(contrast[c("paired_delta", "delta", "gtex_delta")])
  contrast$comparisons <- rowSums(is.finite(deltas))
  contrast$direction <- dplyr::case_when(
    contrast$comparisons == 0L ~ "unavailable",
    contrast$comparisons == 1L ~ "one_comparison",
    rowSums(deltas > 0, na.rm = TRUE) > 0L & rowSums(deltas < 0, na.rm = TRUE) > 0L ~
      "opposite_directions",
    rowSums(deltas == 0, na.rm = TRUE) > 0L ~ "includes_zero",
    TRUE ~ "consistent"
  )
  contrast
}
