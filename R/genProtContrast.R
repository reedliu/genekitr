protCancerCatalog <- function() {
  data.frame(
    study = c("COAD", "UCEC", "GBM", "HNSC", "KIRC", "LIHC", "LUAD", "LUSC", "OV", "PAAD", "UCEC"),
    comparison = c("Colon AC", "Endometrioid AC", "Glioblastoma", "Head and Neck SQCC",
                   "Renal cell carcinoma", "Liver HC", "Lung AC", "Lung SQCC", "Ovary SC",
                   "Pancreatic DAC", "Uterine CEC"),
    tissue = c("colon", "endometrium", "brain", "head and neck", "kidney", "liver",
               "lung", "lung", "ovary", "pancreas", "endometrium"),
    accession = paste0("PDC000", c(116, 125, 204, 221, 127, 198, 234, 153, 110, 270, 439))
  )
}

protContrast <- function(id, study, org, tissue) {
  mouse <- org == "mouse"
  catalog <- if (mouse) data.frame(study = "5xFAD", comparison = "5xFAD vs wild type",
                 tissue = c("cortex", "hippocampus"), accession = "PXD030348") else protCancerCatalog()
  if (!is.null(study)) {
    if (!is.character(study) || !length(study) || anyNA(study) || !is.null(dim(study))) {
      stop("Supply one or more study codes.", call. = FALSE)
    }
    keys <- toupper(trimws(study))
    study_keys <- lapply(catalog[c("study", "accession", "comparison")], toupper)
    if (!all(keys %in% unlist(study_keys, use.names = FALSE))) {
      stop("Available protein contrast studies: ", toString(unique(catalog$study)), ".", call. = FALSE)
    }
    keep <- Reduce(`|`, lapply(study_keys, function(x) x %in% keys))
    catalog <- catalog[keep, , drop = FALSE]
  }
  if (!is.null(tissue)) {
    if (!is.character(tissue) || !length(tissue) || anyNA(tissue) || any(!nzchar(trimws(tissue)))) {
      stop("Supply one or more tissue names.", call. = FALSE)
    }
    guide <- paste0("genProt(org = '", org, "', output = 'contrast')")
    selected <- biosampleMatch(tissue, catalog$tissue, "Protein tissue", guide)
    catalog <- catalog[catalog$tissue %in% selected, , drop = FALSE]
  }
  if (is.null(id)) return(catalog)
  ids <- exprIds(id)
  if (anyNA(ids) || any(!nzchar(ids))) stop("Supply one or more gene identifiers.", call. = FALSE)
  atlas <- protContrastAtlas(org)
  results <- atlas[atlas$comparison %in% catalog$comparison & atlas$tissue %in% catalog$tissue &
                     (toupper(atlas$gene) %in% toupper(ids) |
                      toupper(atlas$ensembl) %in% toupper(ids)), , drop = FALSE]
  rownames(results) <- NULL
  attr(results, "provenance") <- attr(atlas, "provenance")
  message(attr(atlas, "provenance")$source, " | ", attr(atlas, "provenance")$effect_unit)
  if (!nrow(results)) message("No reported protein contrasts for the requested genes and tissues.")
  results
}

protContrastAtlas <- function(org) {
  mouse <- org == "mouse"
  source <- if (mouse) "5xFAD vs wild type (PXD030348)" else "HPA CPTAC cancer contrasts"
  unit <- if (mouse) "Published limma coefficient" else "log2 fold change (tumor vs control)"
  url <- if (mouse) paste0("https://static-content.springer.com/esm/art%3A10.1186%2Fs13073-023-01206-2/",
                          "MediaObjects/13073_2023_1206_MOESM3_ESM.xlsx") else
    "https://www.proteinatlas.org/download/tsv/cancer_cptac.tsv.zip"
  directory <- file.path(tools::R_user_dir("genekitr", "cache"), "protein")
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  cache <- file.path(directory, if (mouse) "pxd030348-contrast.rds" else "hpa-cptac-contrast.rds")
  if (file.exists(cache)) return(readRDS(cache))
  message("Downloading ", source, " for the first protein contrast query.")
  file <- tempfile(tmpdir = directory, fileext = if (mouse) ".xlsx" else ".zip")
  staged <- tempfile(tmpdir = directory)
  on.exit(unlink(c(file, staged)), add = TRUE)
  curl::curl_download(url, file, quiet = !interactive(),
                      handle = curl::new_handle(connecttimeout = 10, timeout = 120))
  rows <- if (mouse) protMouseContrast(file) else protHumanContrast(file)
  if (!nrow(rows) || any(!is.finite(rows$effect)) || any(!is.finite(rows$p_adjust)) ||
      any(rows$p_adjust < 0 | rows$p_adjust > 1)) {
    stop("The protein contrast file has unexpected estimates.", call. = FALSE)
  }
  attr(rows, "provenance") <- list(source = source, organism = org, output = "contrast",
    effect_unit = unit, url = url, sha256 = digest::digest(file = file, algo = "sha256"),
    retrieved = format(Sys.time(), "%Y-%m-%d", tz = "UTC"))
  saveRDS(rows, staged)
  if (!suppressWarnings(file.rename(staged, cache)) && !file.exists(cache)) {
    stop("Could not save the protein contrasts in the cache.", call. = FALSE)
  }
  rows
}

protHumanContrast <- function(file) {
  con <- unz(file, "cancer_cptac.tsv", "rt")
  on.exit(close(con))
  data <- utils::read.delim(con, check.names = FALSE, quote = "")
  catalog <- protCancerCatalog()
  i <- match(data$Cancer, catalog$comparison)
  if (!identical(names(data), c("Cancer", "Gene", "Gene name", "pval_adj", "logFC")) ||
      anyNA(i) || !setequal(data$Cancer, catalog$comparison)) {
    stop("The HPA cancer proteomics file has unexpected comparison labels.", call. = FALSE)
  }
  data.frame(gene = data[["Gene name"]], catalog[i, ], effect = data$logFC,
             p_adjust = data$pval_adj, ensembl = data$Gene, row.names = NULL)
}

protMouseContrast <- function(file) {
  data <- openxlsx::read.xlsx(file, sheet = "Supplementary Excel File 1a",
                              startRow = 2L, sep.names = " ")
  map <- c(cortex = "cortex", hippo = "hippocampus")
  age <- c(Age2 = "2 months", Age5 = "5 months", Age8 = "8 months")
  if (!all(data$tissue %in% names(map)) || !all(data$age %in% names(age))) {
    stop("The 5xFAD protein table has unexpected tissues or ages.", call. = FALSE)
  }
  rows <- lapply(names(map), function(tissue) {
    x <- data[data$tissue == tissue, , drop = FALSE]
    data.frame(gene = x[[paste0("symbol.", tissue)]], study = "5xFAD",
               comparison = "5xFAD vs wild type", tissue = map[[tissue]], accession = "PXD030348",
               stage = unname(age[x$age]), effect = x$coefficient, p_adjust = x[["padj (tg vs wt)"]],
               ensembl = x[[paste0("ensembl gene id.", tissue)]],
               protein_id = x[[paste0("majority protein ids.", tissue)]])
  })
  dplyr::bind_rows(rows)
}
