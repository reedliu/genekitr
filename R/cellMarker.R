#' Find candidate cell types for marker genes
#'
#' Find cell types recorded for human or mouse marker genes across PanglaoDB
#' and the CellMarker_2024 library in Enrichr.
#'
#' @param id One or more gene symbols. A single string can contain a list
#'   separated by spaces, commas or newlines.
#' @param org Use `"human"` or `"mouse"`.
#' @param tissue Optional tissue, such as `"brain"`, `"blood"` or `"lung"`.
#'   Common Chinese tissue names such as `"脑"` and `"肺"` also work.
#' @param view Open a Chinese summary with expandable evidence in the browser.
#' @return A list with ranked `candidates`, matching `evidence`,
#'   `other_tissues` for records outside the selected scope or lacking a
#'   recognized tissue, input symbols and candidate counts in `queries`,
#'   and download status and versions in `sources`.
#' @details PanglaoDB and the CellMarker_2024 library in Enrichr supply
#'   marker records. Ranking prioritizes the number of distinct queried
#'   genes supporting a cell type in one recorded tissue, then catalogue
#'   overlap for individual genes in the same tissue. Catalogues can share
#'   underlying studies. A ranked match is a starting point for checking
#'   cell identity against the sample and additional markers. The first query
#'   downloads the catalogues and caches them locally. The available labels
#'   and tissue names depend on these releases. CellMarker tissue names are
#'   parsed from a known set of suffixes.
#' @examples
#' \donttest{
#' cellMarker("PTPRC")
#' cellMarker(c("P2RY12", "TMEM119"), org = "mouse", tissue = "brain")
#' }
#' @export
cellMarker <- function(id, org = c("human", "mouse"), tissue = NULL, view = FALSE) {
  org <- match.arg(org)
  if (!is.character(id) || !is.null(dim(id)) || !length(id)) {
    stop("Supply one or more gene symbols.", call. = FALSE)
  }
  if (!is.null(tissue) && (!is.character(tissue) || length(tissue) != 1L ||
      is.na(markerTissue(tissue)))) {
    stop("Supply one tissue name.", call. = FALSE)
  }
  if (!is.logical(view) || length(view) != 1L || is.na(view)) {
    stop("'view' must be TRUE or FALSE.", call. = FALSE)
  }
  ids <- unique(unlist(strsplit(id[!is.na(id)], "[,;[:space:]，、]+"), use.names = FALSE))
  ids <- ids[nzchar(ids)]
  if (!length(ids)) stop("Supply one or more gene symbols.", call. = FALSE)

  sources <- markerSources()
  tables <- lapply(seq_len(nrow(sources)), function(i) {
    tryCatch(readMarkerSource(sources[i, ], org), error = identity)
  })
  failed <- vapply(tables, inherits, logical(1), "error")
  sources$status <- ifelse(failed, "unavailable", "available")
  sources$message <- vapply(tables, function(x) if (inherits(x, "error")) conditionMessage(x) else
    NA_character_, character(1))
  records <- dplyr::bind_rows(c(list(emptyMarkerRecords()), tables[!failed]))
  symbols <- toupper(ids)
  if (nrow(records)) symbols <- resolveMarkerSymbols(symbols, records)
  evidence <- unique(records[records$gene %in% symbols, setdiff(names(records), "aliases"), drop = FALSE])
  evidence$tissue <- markerTissue(evidence$tissue)
  evidence$cell_type <- markerCellName(evidence$cell_type)
  within <- rep(TRUE, nrow(evidence))
  if (!is.null(tissue)) within <- markerTissueScope(evidence$tissue, tissue)
  scoped <- evidence[within, , drop = FALSE]
  other <- evidence[!within, , drop = FALSE]
  queries <- data.frame(input = ids, gene = symbols,
                        candidate_types = vapply(symbols, function(gene) {
                          length(unique(scoped$cell_type[scoped$gene == gene]))
                        }, integer(1)),
                        other_types = vapply(symbols, function(gene) {
                          length(unique(other$cell_type[other$gene == gene]))
                        }, integer(1)))
  result <- structure(list(candidates = rankMarkerCells(scoped), evidence = scoped,
                           other_tissues = other, queries = queries, sources = sources,
                           organism = org, tissue = tissue), class = "genekitr_markers")
  if (view) utils::browseURL(writeMarkerReport(result))
  result
}

markerSources <- function() {
  data.frame(source = c("PanglaoDB", "CellMarker"),
             version = c("2020-03-27", "CellMarker_2024 via Enrichr"),
             url = c("https://panglaodb.se/markers/PanglaoDB_markers_27_Mar_2020.tsv.gz",
                     "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=CellMarker_2024"))
}

emptyMarkerRecords <- function() {
  data.frame(source = character(), gene = character(), cell_type = character(),
             tissue = character(), original_label = character(),
             original_tissue = character(), aliases = character())
}

markerArchive <- function(source) {
  directory <- file.path(tools::R_user_dir("genekitr", "cache"), "markers")
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  file <- if (source$source == "PanglaoDB") "panglaodb-2020-03-27.tsv.gz" else "cellmarker-2024.gmt"
  target <- file.path(directory, file)
  if (file.exists(target)) return(target)
  message("Downloading ", source$source, " (", source$version, ") for the first marker query.")
  temporary <- tempfile(tmpdir = directory)
  on.exit(unlink(temporary))
  curl::curl_download(source$url, temporary, quiet = !interactive(),
                      handle = curl::new_handle(connecttimeout = 8, timeout = 60))
  connection <- if (source$source == "PanglaoDB") gzfile(temporary) else file(temporary)
  header <- readLines(connection, n = 1L, warn = FALSE)
  close(connection)
  valid <- length(header) == 1L && if (source$source == "PanglaoDB") {
    startsWith(header, "species\tofficial gene symbol\tcell type\t")
  } else {
    grepl(" (Human|Mouse)\t", header)
  }
  if (!valid) stop("The marker download returned an unexpected format.", call. = FALSE)
  if (!file.rename(temporary, target) && !file.exists(target)) {
    stop("Could not save the marker catalogue.", call. = FALSE)
  }
  target
}

readMarkerSource <- function(source, org) {
  path <- markerArchive(source)
  if (source$source == "PanglaoDB") {
    table <- utils::read.delim(path, quote = "", check.names = FALSE)
    species <- if (org == "human") "Hs" else "Mm"
    include <- grepl(paste0("\\b", species, "\\b"), table$species)
    table <- table[include, , drop = FALSE]
    return(data.frame(source = "PanglaoDB", gene = toupper(table[["official gene symbol"]]),
                      cell_type = table[["cell type"]], tissue = table$organ,
                      original_label = table[["cell type"]], original_tissue = table$organ,
                      aliases = table$nicknames))
  }
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  entries <- strsplit(lines[nzchar(lines)], "\t", fixed = TRUE)
  species <- if (org == "human") "Human" else "Mouse"
  labels <- vapply(entries, "[[", character(1), 1L)
  use <- endsWith(labels, paste0(" ", species)) & lengths(entries) > 2L
  entries <- entries[use]
  labels <- labels[use]
  parsed <- parseMarkerLabels(sub(" (Human|Mouse)$", "", labels))
  genes <- lapply(entries, function(entry) toupper(trimws(entry[-c(1L, 2L)])))
  data.frame(source = rep("CellMarker", sum(lengths(genes))),
             gene = as.character(unlist(genes, use.names = FALSE)),
             cell_type = rep(parsed$cell, lengths(genes)), tissue = rep(parsed$tissue, lengths(genes)),
             original_label = rep(labels, lengths(genes)), original_tissue = rep(parsed$tissue, lengths(genes)),
             aliases = rep(NA_character_, sum(lengths(genes))))
}

parseMarkerLabels <- function(labels) {
  # Enrichr encodes tissue as a suffix. Keep the full label if the suffix
  # cannot be separated using a known tissue term.
  tissues <- c("abdominal adipose tissue", "adipose tissue", "embryonic prefrontal cortex",
               "superior frontal gyrus", "prefrontal cortex", "cerebral cortex", "frontal cortex",
               "entorhinal cortex", "peripheral blood mononuclear cell", "peripheral blood",
               "umbilical cord blood", "bone marrow", "lymphoid tissue", "lymph node",
               "fetal kidney", "fetal gonad", "heart muscle", "embryonic heart", "bronchial vessel",
               "spinal cord", "small intestine", "large intestine", "mammary gland",
               "blood vessel", "bile duct", "skeletal muscle", "sciatic nerve", "smooth muscle",
               "brain", "cerebellum", "hippocampus", "hypothalamus", "retina", "meninge",
               "blood", "lymph", "spleen", "thymus", "immune system", "lung", "lungs", "alveolus",
               "trachea", "breast", "kidney", "liver", "pancreas", "heart", "placenta",
               "bladder", "prostate", "ovary", "testis", "skin", "stomach", "colon",
               "colorectum", "intestine", "esophagus", "embryo", "eye", "thyroid", "undefined")
  tissues <- tissues[order(nchar(tissues), decreasing = TRUE)]
  suffix <- vapply(tolower(labels), function(label) {
    matches <- tissues[endsWith(label, paste0(" ", tissues))]
    if (length(matches)) matches[1L] else NA_character_
  }, character(1), USE.NAMES = FALSE)
  cell <- labels
  known <- !is.na(suffix)
  cell[known] <- substr(labels[known], 1L, nchar(labels[known]) - nchar(suffix[known]) - 1L)
  suffix[suffix %in% "undefined"] <- NA_character_
  list(cell = trimws(cell), tissue = suffix)
}

markerTissue <- function(tissue) {
  key <- tolower(trimws(tissue))
  key[key %in% c("lungs", "肺")] <- "lung"
  key[key %in% c("脑", "大脑")] <- "brain"
  key[key %in% c("血液", "whole blood")] <- "blood"
  key[key %in% c("骨髓")] <- "bone marrow"
  key[key %in% c("肝", "肝脏")] <- "liver"
  key[key %in% c("脾", "脾脏")] <- "spleen"
  key[key %in% c("心脏")] <- "heart"
  key[key %in% c("肾", "肾脏")] <- "kidney"
  key[key %in% c("", "na", "undefined")] <- NA_character_
  key
}

markerTissueScope <- function(tissues, tissue) {
  key <- markerTissue(tissue)
  group <- switch(key,
    brain = c("brain", "cerebellum", "hippocampus", "hypothalamus", "meninge",
              "embryonic prefrontal cortex", "superior frontal gyrus", "prefrontal cortex",
              "cerebral cortex", "frontal cortex", "entorhinal cortex"),
    blood = c("blood", "peripheral blood", "peripheral blood mononuclear cell"),
    lung = c("lung", "alveolus", "bronchial vessel"),
    key
  )
  !is.na(tissues) & tissues %in% group
}

markerCellName <- function(label) {
  key <- tolower(gsub("[[:space:]]+", " ", trimws(label)))
  key <- sub(" cells$", " cell", key)
  groups <- list(
    Microglia = c("microglia", "microglial cell"),
    Platelet = "platelets",
    "Alveolar type II cell" = c("alveolar cell type 2", "alveolar type ii (atii) cell",
                               "pulmonary alveolar type ii cell", "alveolar pneumocyte type ii",
                               "type ii pneumocyte"),
    "Naive B cell" = c("naive b cell", "b cells naive"),
    "Memory B cell" = c("memory b cell", "b cells memory")
  )
  for (name in names(groups)) key[key %in% groups[[name]]] <- tolower(name)
  key[key == "b cell"] <- "B cell"
  key[key == "t cell"] <- "T cell"
  key
}

resolveMarkerSymbols <- function(symbols, records) {
  reference <- unique(records[c("gene", "aliases")])
  reference <- reference[!is.na(reference$aliases) & nzchar(reference$aliases), , drop = FALSE]
  aliases <- strsplit(toupper(reference$aliases), "|", fixed = TRUE)
  lookup <- split(rep(reference$gene, lengths(aliases)), trimws(unlist(aliases, use.names = FALSE)))
  for (i in which(!symbols %in% records$gene)) {
    canonical <- unique(lookup[[symbols[i]]])
    if (length(canonical) == 1L) symbols[i] <- canonical
  }
  symbols
}

rankMarkerCells <- function(evidence) {
  if (!nrow(evidence)) {
    return(data.frame(cell_type = character(), genes = character(), tissue_support = character(),
                      genes_in_tissue = integer(), shared_genes_in_tissue = integer(),
                      same_tissue_catalogues = integer(), catalogues = integer(),
                      shared_tissues = character()))
  }
  entries <- split(evidence, evidence$cell_type)
  result <- dplyr::bind_rows(lapply(entries, function(cell) {
    known <- cell[!is.na(cell$tissue), , drop = FALSE]
    tissues <- split(known, known$tissue)
    gene_count <- vapply(tissues, function(x) length(unique(x$gene)), integer(1))
    catalogue_count <- vapply(tissues, function(x) length(unique(x$source)), integer(1))
    shared <- vapply(tissues, function(x) {
      sum(vapply(split(x$source, x$gene), function(s) length(unique(s)) > 1L, logical(1)))
    }, integer(1))
    best <- gene_count == max(c(0L, gene_count))
    best <- best & shared == max(c(0L, shared[best]))
    best <- best & catalogue_count == max(c(0L, catalogue_count[best]))
    support <- vapply(names(tissues)[best], function(tissue) {
      paste0(tissue, " (", toString(sort(unique(tissues[[tissue]]$gene))), ")")
    }, character(1))
    data.frame(cell_type = cell$cell_type[1L], genes = toString(sort(unique(cell$gene))),
               tissue_support = paste(support, collapse = " · "),
               genes_in_tissue = max(c(0L, gene_count[best])),
               shared_genes_in_tissue = max(c(0L, shared[best])),
               same_tissue_catalogues = max(c(0L, catalogue_count[best])),
               catalogues = length(unique(cell$source)),
               shared_tissues = toString(names(tissues)[shared > 0L]))
  }))
  result[order(-result$genes_in_tissue, -result$shared_genes_in_tissue,
               -result$same_tissue_catalogues, -result$catalogues,
               result$cell_type, method = "radix"), , drop = FALSE]
}

#' @export
print.genekitr_markers <- function(x, ...) {
  cat("细胞候选（", if (x$organism == "human") "人" else "小鼠", "）\n", sep = "")
  if (!is.null(x$tissue)) cat("组织范围 ", x$tissue, "\n", sep = "")
  if (nrow(x$candidates)) {
    summary <- utils::head(x$candidates[c("cell_type", "tissue_support",
                                          "shared_tissues", "catalogues")], 10L)
    summary$tissue_support[!nzchar(summary$tissue_support)] <- "组织未标明"
    summary$shared_tissues[!nzchar(summary$shared_tissues)] <- "—"
    names(summary) <- c("候选细胞", "组织与共同 marker", "数据库记录一致的组织", "来源数")
    print(summary, row.names = FALSE, right = FALSE)
    if (nrow(x$candidates) > 10L) cat("共 ", nrow(x$candidates), " 个候选，完整结果见 candidates。\n", sep = "")
  } else {
    cat("在所选范围内未找到匹配记录。\n")
  }
  if (any(x$queries$candidate_types > 1L)) {
    cat("有基因关联多个候选细胞。请结合组织与共同出现的 marker 核对。\n")
  }
  if (nrow(x$other_tissues)) cat("所选范围外或组织未标明的记录见 other_tissues。\n")
  if (any(x$sources$status == "unavailable")) {
    cat("未能读取 ", toString(x$sources$source[x$sources$status == "unavailable"]), "，详情见 sources。\n", sep = "")
  }
  invisible(x)
}
