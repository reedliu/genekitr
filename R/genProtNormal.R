protNormal <- function(id, org, tissue) {
  if (!is.null(id) && (!is.character(id) || !length(id) || !is.null(dim(id)) ||
                       anyNA(id) || any(!nzchar(trimws(id))))) {
    stop("Supply one or more gene symbols or source identifiers.", call. = FALSE)
  }
  if (!is.null(tissue) && (!is.character(tissue) || !length(tissue) || !is.null(dim(tissue)) ||
                           anyNA(tissue) || any(!nzchar(trimws(tissue))))) {
    stop("Supply one or more tissue names.", call. = FALSE)
  }
  atlas <- protNormalAtlas(org)
  labels <- atlas$tissues
  if (!is.null(tissue)) {
    guide <- paste0("genProt(study = 'normal', org = '", org, "')")
    aliases <- if (org == "mouse") c(kidney = "Kidneys", smallintestine = "Small intestine")
    labels <- unique(biosampleMatch(tissue, labels, "Protein tissue", guide, aliases = aliases))
  }
  if (is.null(id)) return(data.frame(tissue = labels))
  tokens <- unique(toupper(trimws(id)))
  x <- atlas$data[atlas$data$tissue %in% labels, , drop = FALSE]
  results <- lapply(tokens, function(token) {
    matches <- which(toupper(x$gene) == token | toupper(x[[atlas$id_column]]) == token)
    if (length(matches)) return(x[matches, , drop = FALSE])
    absent <- x[rep(NA_integer_, length(labels)), , drop = FALSE]
    absent$gene <- id[match(token, toupper(trimws(id)))]
    absent$tissue <- labels
    absent
  })
  x <- unique(dplyr::bind_rows(results))
  rownames(x) <- NULL
  attr(x, "provenance") <- atlas$provenance
  message(atlas$provenance$source, " | ", atlas$provenance$protein_unit)
  x
}

protNormalAtlas <- function(org) {
  human <- org == "human"
  source <- if (human) "Human Protein Atlas" else "Giansanti et al. mouse proteome atlas"
  version <- if (human) "hpa-ms-tissue" else "pxd030983"
  url <- if (human) "https://www.proteinatlas.org/download/tsv/ms_tissue.tsv.zip" else
    paste0("https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-022-01526-y/",
           "MediaObjects/41592_2022_1526_MOESM4_ESM.xlsx")
  directory <- file.path(tools::R_user_dir("genekitr", "cache"), "protein")
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  cache <- file.path(directory, paste0(version, ".rds"))
  if (file.exists(cache)) return(readRDS(cache))
  message("Downloading ", source, " for the first normal tissue query.")
  raw <- tempfile(tmpdir = directory, fileext = if (human) ".zip" else ".xlsx")
  staged <- tempfile(tmpdir = directory, fileext = ".rds")
  on.exit(unlink(c(raw, staged)), add = TRUE)
  curl::curl_download(url, raw, quiet = !interactive(),
                      handle = curl::new_handle(connecttimeout = 10, timeout = 120))
  data <- if (human) protHpaAtlas(raw) else protMouseAtlas(raw)
  checksum <- digest::digest(file = raw, algo = "sha256")
  release <- if (!human) "PXD030983, Supplementary Table 1" else
    if (checksum == "d501c5bf55e6cfd54fce6e4cdfa1231938d4cd000af6d2ef5c75687744e27178")
      "26.0 (Ensembl 109)" else "HPA tissue MS download"
  atlas <- list(data = data, tissues = sort(unique(data$tissue)),
                id_column = if (human) "ensembl" else "protein_id",
                provenance = list(source = source, study = "normal", organism = org,
                  protein_unit = if (human) "MS intensity" else "log10 iBAQ",
                  version = release, sha256 = checksum,
                  url = url, retrieved = format(Sys.time(), "%Y-%m-%d", tz = "UTC")))
  saveRDS(atlas, staged)
  if (!suppressWarnings(file.rename(staged, cache)) && !file.exists(cache)) {
    stop("Could not save the normal protein atlas in the cache.", call. = FALSE)
  }
  atlas
}

protHpaAtlas <- function(file) {
  input <- unz(file, "ms_tissue.tsv", open = "rt")
  on.exit(close(input))
  data <- utils::read.delim(input, check.names = FALSE, quote = "", na.strings = "",
                            colClasses = c("character", "character", "character", "numeric"))
  if (!identical(names(data), c("Gene", "Gene name", "Tissue", "Intensity")) ||
      !nrow(data) || anyNA(data[c("Gene", "Gene name", "Tissue")]) ||
      anyDuplicated(data[c("Gene", "Tissue")]) || any(data$Intensity < 0, na.rm = TRUE)) {
    stop("The Human Protein Atlas tissue protein file has unexpected contents.", call. = FALSE)
  }
  names(data) <- c("ensembl", "gene", "tissue", "protein")
  data[c("gene", "tissue", "protein", "ensembl")]
}

protMouseAtlas <- function(file) {
  meta <- openxlsx::read.xlsx(file, sheet = "Sample information")
  samples <- meta$Sample.name[which(meta$Tissue == "Yes" & meta$Proteome == "Yes")]
  sheet <- "Supplementary Table 1"
  header <- openxlsx::read.xlsx(file, sheet = sheet, rows = 1, colNames = FALSE, skipEmptyCols = FALSE)
  columns <- match(c("PROTEIN_ID", "GENE_NAME", paste("IBAQ (Log10)", samples)), unlist(header[1, ]))
  if (length(samples) != 41L || anyNA(columns) || anyDuplicated(samples)) {
    stop("The mouse protein atlas has unexpected tissue columns.", call. = FALSE)
  }
  data <- openxlsx::read.xlsx(file, sheet = sheet, cols = sort(columns), sep.names = " ")
  data <- data[c("PROTEIN_ID", "GENE_NAME", paste("IBAQ (Log10)", samples))]
  values <- data[-c(1L, 2L)]
  if (anyNA(data$PROTEIN_ID) || anyDuplicated(data$PROTEIN_ID) ||
      !all(vapply(values, is.numeric, logical(1L)))) {
    stop("The mouse protein atlas has unexpected protein groups or intensities.", call. = FALSE)
  }
  data.frame(gene = rep(data$GENE_NAME, times = length(samples)),
             tissue = rep(gsub(".", " ", samples, fixed = TRUE), each = nrow(data)),
             protein = unlist(values, use.names = FALSE),
             protein_id = rep(data$PROTEIN_ID, times = length(samples)))
}
