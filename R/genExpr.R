#' Look up gene expression across tissues or cohorts
#'
#' Find where a gene is expressed using human or mouse references for cancer,
#' development or immunity.
#' @param id One or more gene symbols or source-supported gene IDs. A single
#'   string can contain a list separated by spaces, commas or newlines.
#'   TCGA and BrainSpan also accept Entrez Gene IDs.
#' @param atlas One or more data sources. Human defaults to \code{"toil"}.
#'   Mouse defaults to \code{"immune"}. See Details for the available sources
#'   and the questions each answers.
#' @param study One or more TCGA cancer codes for UCSC Xena, such as
#'   \code{"BRCA"} or \code{c("BRCA", "LUAD")}. The default uses all available
#'   cancer types. A cBioPortal PanCancer Atlas study ID selects that profile.
#'   Use \code{listStudies()} for human cancer names and codes.
#'   For mouse tumors, supply model names such as \code{"MC38"} or
#'   \code{c("MC38", "CT26")}. Browse with
#'   \code{listStudies(source = "mouse_tumor")}.
#' @param tissue Optional GTEx tissue, developmental brain region or fetal organ.
#'   Names ignore case and accept unique partial matches. Use
#'   \code{listBiosamples(source = "gtex")} to see GTEx tissue names.
#' @param cell Optional cell names for \code{"immune"}, \code{"cell"},
#'   \code{"dice"} or \code{"fetal"}. Use \code{listBiosamples()} to find labels.
#' @param org Species, \code{"human"} or \code{"mouse"}.
#' @param condition Optional sample filter for GTEx and cancer sources.
#'   Use \code{"normal"} for the normal reference, \code{"adjacent"} for
#'   tumor-adjacent tissue, or \code{"tumor"} for tumor samples.
#'   \code{"disease"} also selects tumor samples in these cancer sources.
#'   Filtered results use one row per reported sample group.
#' @param output \code{"simple"} (default) for expression values with group labels
#'   or \code{"full"} for the detailed expression table. \code{"data"} is an alias for
#'   \code{"full"}. Use \code{"contrast"} for cancer comparisons, \code{"top"}
#'   for expression peaks, \code{"activation"} for DICE T-cell comparisons,
#'   \code{"status"} for lookup details, or \code{"sources"} for reference metadata.
#'   The former \code{"list"} option now returns the full table.
#' @return A data frame. In \code{"simple"} and \code{"full"}, \code{group}
#'   identifies the cell population for immune and single-cell atlases, the
#'   brain region for \code{"dev"}, or the cell type within \code{tissue} for
#'   \code{"fetal"}. For \code{"dev"}, read \code{group} with \code{stage}, the
#'   developmental age. For \code{"fetal"}, \code{detected_fraction} is the
#'   proportion of cells with detectable expression, on a 0 to 1 scale.
#'   A single Toil or Xena TCGA Pan-Cancer query in \code{"simple"} gives one
#'   row per gene and cancer with donor medians by sample type.
#'
#'   \code{"full"} adds available quartiles (\code{q25}, \code{q75}),
#'   observation counts (\code{n}), distinct donor counts (\code{donors})
#'   and the input ID when it differs from the reported gene. Multi-atlas
#'   expression tables include \code{atlas}. The console reports the units.
#' @details
#'   \describe{
#'     \item{Immune and cell types}{
#'       For human, use \code{atlas = "immune"} for HPA blood immune
#'       populations (nTPM), \code{"cell"} for HPA single-cell types
#'       across tissues (nCPM), or \code{"dice"} for mean expression (TPM)
#'       across immune populations and activation conditions. For mouse,
#'       use \code{org = "mouse", atlas = "immune"} for ImmGen median CPM
#'       by immune population.
#'     }
#'     \item{Development}{
#'       Use \code{atlas = "dev"} for median RNA-seq expression (RPKM) across
#'       human brain regions and ages in BrainSpan, with donor counts per
#'       region and age. BrainSpan downloads and caches the requested gene blocks.
#'       Large batches and failed index queries use the original ZIP archive.
#'       With \code{org = "mouse"},
#'       \code{"dev"} gives median in situ hybridization expression energy by
#'       Allen brain region and age. Use human \code{atlas = "fetal"} to
#'       compare cell types within fetal organs using CPM and detection
#'       fraction. Set \code{tissue} to focus on one or more organs.
#'     }
#'     \item{Tissues and tumors}{
#'       Use \code{atlas = "gtex"} for human normal tissue median TPM,
#'       \code{"toil"} for TCGA tumor, TCGA adjacent normal and matched GTEx
#'       tissue medians on the \code{log2(TPM + 0.001)} scale, or
#'       \code{"tcga"} (alias \code{"tumor"}) for TCGA tumor and adjacent
#'       normal on the Xena \code{log2(norm_value + 1)} scale. Unavailable
#'       comparators are \code{NA}. For mouse, \code{atlas = "tumor"} gives
#'       median TPM by syngeneic model and treatment condition.
#'     }
#'   }
#'
#'   Use \code{output = "sources"} for units and reference links. Interpret
#'   expression values within their source and scale.
#'
#'   \code{"top"} shows up to three positive ranks for GTEx, HPA immune and
#'   single-cell data, DICE, the fetal atlas (within each organ), ImmGen and
#'   untreated baseline mouse tumors. For DICE, \code{"activation"} gives
#'   the resting and activated means for naive CD4 and CD8 T cells, the
#'   difference, and their ratio when the resting mean is positive.
#'
#'   \code{"contrast"} adds descriptive differences and donor counts. \code{delta}
#'   subtracts the TCGA normal median from the tumor median. \code{paired_delta}
#'   summarizes within-donor differences. For Toil, \code{gtex_delta} uses the
#'   matched GTEx tissue. Counts below ten indicate sparse groups.
#' @seealso \code{\link{plotExpr}()}, \code{\link{listBiosamples}()}, \code{\link{listStudies}()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#genexpr}{Online function guide}
#' @export
#' @examples
#' \donttest{
#' # Human and mouse immune populations
#' head(genExpr("FOXP3", atlas = "immune"))
#' genExpr("IL2RA", atlas = "dice", output = "activation")
#' head(genExpr("Spp1", atlas = "immune", org = "mouse"))
#'
#' # Brain regions and developmental ages
#' head(genExpr("MBP", atlas = "dev", output = "full"))
#' head(genExpr("Mbp", atlas = "dev", org = "mouse", output = "full"))
#'
#' # Cell types and detection in one fetal organ
#' genExpr("SPP1", atlas = "fetal", tissue = "Cerebrum", output = "top")
#'
#' # Normal tissue and cancer cohorts
#' head(genExpr("TFAP2A", atlas = "gtex"))
#' genExpr("TFAP2A", study = "LUAD", output = "full")
#' }
genExpr <- function(id, atlas = "toil", study = NULL, tissue = NULL, org = "human",
                    output = "simple", cell = NULL, condition = NULL) {
  org <- match.arg(org, c("human", "mouse"))
  condition <- biosampleConditions(condition)
  if (missing(atlas)) {
    if (org == "mouse" && identical(condition, "normal")) {
      stop("For mouse reference RNA, choose atlas = 'dev' or 'immune'.",
           call. = FALSE)
    }
    if (org == "mouse") atlas <- if (is.null(condition)) "immune" else "tumor"
    if (org == "human" && identical(condition, "normal") && is.null(study)) atlas <- "gtex"
  }
  if (org == "human" && !is.null(study) && any(atlas %in% c("tcga", "toil", "tumor"))) {
    study <- studyCodes(study)
  }
  exprLookup(id, atlas, study, tissue, org, output, cell, condition = condition)
}

exprAtlasPlan <- function(atlas, study, tissue, org, cell) {
  choices <- if (org == "mouse") c("tumor", "dev", "immune") else
    c("gtex", "tcga", "immune", "dev", "cell", "dice", "fetal", "tumor", "toil")
  atlas <- unique(match.arg(atlas, choices, several.ok = TRUE))
  mouse_sources <- c(tumor = "mouse_tumor", dev = "mouse_dev", immune = "mouse_immune")
  providers <- if (org == "mouse") unname(mouse_sources[atlas]) else
    replace(atlas, atlas == "tumor", "tcga")
  keep <- !duplicated(providers)
  atlas <- atlas[keep]
  providers <- providers[keep]
  tissue_atlases <- c("fetal", "gtex", "dev")
  cell_atlases <- c("immune", "cell", "dice", "fetal")
  if (!is.null(tissue) && (!any(atlas %in% tissue_atlases) || !is.character(tissue) ||
      !length(tissue) || !is.null(dim(tissue)) || anyNA(tissue) || any(!nzchar(trimws(tissue))))) {
    stop("Use 'tissue' with the GTEx, developmental or fetal atlas.", call. = FALSE)
  }
  if (!is.null(cell) && (!any(atlas %in% cell_atlases) || !is.character(cell) ||
      !length(cell) || !is.null(dim(cell)) || anyNA(cell) || any(!nzchar(trimws(cell))))) {
    stop("Use 'cell' with an immune, single-cell, DICE or fetal atlas.", call. = FALSE)
  }
  if (org == "mouse" && !is.null(study) &&
      (!"tumor" %in% atlas || !is.character(study) || !length(study) ||
       anyNA(study) || any(!nzchar(trimws(study))))) {
    stop("Use 'study' with the mouse tumor atlas. Run listStudies(source = 'mouse_tumor') for model names.",
         call. = FALSE)
  }
  if ("toil" %in% providers && isExprPortalStudy(study)) {
    stop("Use TCGA cancer codes such as \"LUAD\" with atlas = \"toil\".", call. = FALSE)
  }
  if (any(c("tcga", "toil") %in% providers) && !is.null(study) && !isExprPortalStudy(study) &&
      (!is.character(study) || !length(study) || anyNA(study) ||
       any(!grepl("^[A-Za-z]{2,5}$", study)))) {
    stop("Supply TCGA cancer codes or a cBioPortal PanCancer Atlas study ID.", call. = FALSE)
  }
  list(atlas = atlas, providers = providers, tissue_atlases = tissue_atlases, cell_atlases = cell_atlases)
}

exprLookup <- function(id, atlas, study, tissue, org, output, cell, with_status = FALSE, condition = NULL) {
  ids <- exprIds(id)
  plan <- exprAtlasPlan(atlas, study, tissue, org, cell)
  atlas <- plan$atlas
  providers <- plan$providers
  output <- match.arg(output, c("simple", "full", "data", "contrast", "top", "activation",
                               "status", "sources", "list"))
  if (output == "list") {
    message('output = "list" now returns the full expression data frame. Use output = "full".')
  }
  if (output %in% c("data", "list")) output <- "full"
  if (!is.null(condition) &&
      (!all(providers %in% c("gtex", "toil", "tcga", "mouse_tumor")) ||
       !output %in% c("simple", "full", "status", "sources"))) {
    stop("Use 'condition' with GTEx or a cancer atlas and 'simple' or 'full' results.", call. = FALSE)
  }
  portal <- isExprPortalStudy(study)
  toil_simple <- identical(providers, "toil") && output == "simple" && is.null(condition)
  valid <- !is.na(ids) & nzchar(ids)
  sources <- dplyr::bind_rows(lapply(providers, exprSource, study = study))
  sources$atlas <- atlas
  sources$organism <- org
  if (output == "sources") return(sources)
  multiple <- length(providers) > 1L
  if (output != "status" && !with_status) {
    labels <- paste0(sources$release, " (", sources$unit, ")")
    if (multiple) labels <- paste0("[", sources$atlas, "] ", labels)
    message(paste(labels, collapse = " | "))
  }
  result <- Map(function(label, source) {
    data <- NULL
    error <- NULL
    contrast <- NULL
    if (any(valid)) {
      data <- tryCatch({
        rows <- switch(source, gtex = exprGtex(ids), tcga = {
                                if (portal) exprTcga(ids, study) else exprXena(ids, study)
                              },
                              toil = if (toil_simple) exprToilMedians(ids, study) else exprToil(ids, study),
                              immune = exprImmune(ids), dev = exprBrainSpan(ids),
                              cell = exprSingleCell(ids), dice = exprDice(ids),
                              fetal = exprFetal(ids, tissue), mouse_tumor = exprMouseTumor(ids, study),
                              mouse_dev = exprMouseDev(ids), mouse_immune = exprMouseImmune(ids))
        filter <- if (label %in% c("gtex", "dev")) tissue else if (label %in% plan$cell_atlases) cell
        if (length(filter) && NROW(rows)) {
          field <- if (label %in% plan$tissue_atlases && label != "fetal") "tissue or region" else "cell"
          guide <- paste0("listBiosamples(source = '", label, "', org = '", org, "')")
          if (source == "mouse_dev") {
            guide <- paste0("listBiosamples(source = 'dev', org = 'mouse', id = <gene>)")
          }
          selected <- biosampleMatch(filter, rows$group, field, guide)
          rows <- rows[rows$group %in% selected, , drop = FALSE]
        }
        rows
      },
                       error = function(e) {
                         error <<- conditionMessage(e)
                         NULL
                       })
      if (!toil_simple && (source == "toil" || (source == "tcga" && !portal))) {
        contrast <- data$contrast
        data <- data$data
        if ("toil" %in% providers && NROW(contrast)) contrast$atlas <- label
      }
    }
    if (!is.null(condition) && NROW(data)) {
      data$condition <- if (source == "gtex") "normal" else
        biosampleTumorCondition(if (portal && source == "tcga") data$group else data$sample_type)
      data <- data[biosampleConditionKeep(data$condition, condition), , drop = FALSE]
    }
    if (source == "dev" && output != "status" && NROW(data)) {
      single_donor <- sum(data$donors %in% 1L)
      if (single_donor) {
        message("BrainSpan: ", single_donor, " of ", nrow(data),
                " gene-region-age rows have one donor. See the 'donors' column.")
      }
    }
    status <- rep(if (is.null(error)) "not_found" else "unavailable", length(ids))
    status[!valid] <- "missing_input"
    if (!is.null(data)) status[data$input_row] <- "available"
    status <- data.frame(input_id = ids, atlas = label, status = status,
                         message = if (is.null(error)) NA_character_ else error)
    if (!is.null(data) && !toil_simple) data$atlas <- rep(label, nrow(data))
    list(data = data, status = status, contrast = contrast)
  }, atlas, providers)
  status <- dplyr::bind_rows(lapply(result, "[[", "status"))
  if (output == "status") return(status)
  if (!with_status) exprLookupMessages(status, sum(!valid))
  if (toil_simple) {
    data <- result[[1L]]$data
    if (is.null(data)) return(exprSimpleContrast(exprEmptyContrast(toil = TRUE)))
    return(data[setdiff(names(data), "input_row")])
  }
  tcga_simple <- output == "simple" && identical(providers, "tcga") && !portal && is.null(condition)
  if (output == "contrast" || tcga_simple) {
    template <- exprEmptyContrast(toil = "toil" %in% providers)
    contrast <- dplyr::bind_rows(c(list(template), lapply(result, "[[", "contrast")))
    if (output == "contrast") {
      return(exprResultTable(contrast, all(c("toil", "tcga") %in% providers)))
    }
    return(exprSimpleContrast(contrast))
  }
  template <- exprRows(integer(), character(), character(), character(), numeric())
  template$atlas <- character()
  if (!is.null(condition)) template$condition <- character()
  if (any(providers %in% c("tcga", "toil", "mouse_tumor")) && !portal) {
    template$sample_type <- character()
  }
  if ("toil" %in% providers) template$cohort <- character()
  if ("fetal" %in% providers) {
    template$tissue <- character()
    template$detected_fraction <- numeric()
  }
  if ("mouse_dev" %in% providers) {
    template$region_id <- integer()
    template$region_acronym <- character()
    template$age_days <- numeric()
  }
  data <- dplyr::bind_rows(c(list(template), lapply(result, "[[", "data")))
  table <- switch(output,
    simple = exprProfileTable(data, providers),
    full = exprProfileTable(data, providers, full = TRUE),
    top = exprTop(data, org),
    activation = exprActivation(data)
  )
  table <- exprResultTable(table, multiple)
  if (with_status) return(list(data = table, status = status, sources = sources, rows = data))
  table
}

#' @rdname genExpr
#' @export
geneExpr <- genExpr

exprIds <- function(id) {
  if ((!is.character(id) && !is.numeric(id)) || !is.null(dim(id)) || !length(id)) {
    stop("Supply one or more gene IDs.", call. = FALSE)
  }
  ids <- trimws(as.character(id))
  if (length(ids) == 1L && !is.na(ids) && nzchar(ids)) {
    pieces <- strsplit(ids, "[,;[:space:]\uFF0C\u3001]+")[[1L]]
    if (any(nzchar(pieces))) ids <- pieces[nzchar(pieces)]
  }
  ids
}

exprSource <- function(atlas, study = NULL) {
  switch(atlas,
    gtex = data.frame(atlas = atlas, release = "GTEx v8", unit = "TPM",
      url = paste0("https://storage.googleapis.com/adult-gtex/bulk-gex/v8/rna-seq/",
                   "GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz")),
    immune = data.frame(atlas = atlas, release = "HPA Immune Cell",
      unit = "nTPM", url = "https://www.proteinatlas.org/download/tsv/rna_immune_cell.tsv.zip"),
    cell = data.frame(atlas = atlas, release = "HPA Single Cell Type",
      unit = "nCPM", url = "https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip"),
    dev = data.frame(atlas = atlas, release = "BrainSpan RNA-seq, Gencode v10", unit = "RPKM",
      url = "https://www.brainspan.org/api/v2/well_known_file_download/267666525"),
    dice = data.frame(atlas = atlas, release = "DICE immune cell expression (Schmiedel et al., 2018)",
      unit = "TPM", url = "https://dice-database.org/download/mean_tpm_merged.csv",
      annotation_url = "https://www.proteinatlas.org/download/tsv/rna_immune_cell_schmiedel.tsv.zip"),
    fetal = data.frame(atlas = atlas, release = "Human Fetal Cell Atlas (GEO GSE156793)",
      unit = "CPM", url = exprFetalURL("S6_gene_expression_celltype"),
      detection_url = exprFetalURL("S7_gene_fraction_celltype"),
      annotation_url = exprFetalURL("S2_Metadata_genes")),
    toil = exprToilSource(study),
    mouse_tumor = data.frame(atlas = atlas, release = "Mouse syngeneic tumor models (GEO GSE281579)",
      unit = "TPM", url = paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE281nnn/GSE281579/suppl/",
                                 "GSE281579_processed_data_TPM.tsv.gz"),
      study = if (is.null(study)) "All available models" else toString(study)),
    mouse_dev = data.frame(atlas = atlas, release = "Allen Developing Mouse Brain Atlas",
      unit = "ISH expression energy", url = "https://developingmouse.brain-map.org/"),
    mouse_immune = data.frame(atlas = atlas, release = "ImmGen ULI RNA-seq (GEO GSE109125, GENCODE vM25)",
      unit = "CPM", url = paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE109nnn/GSE109125/suppl/",
                                 "GSE109125_Gene_count_table_GENCODE_vM25.csv.gz")),
    tcga = if (isExprPortalStudy(study)) {
      data.frame(atlas = atlas, release = study, unit = "Batch-normalized RSEM",
                 url = paste0("https://www.cbioportal.org/study/summary?id=", study))
    } else {
      exprXenaSource(study)
    }
  )
}

isExprPortalStudy <- function(study) {
  is.character(study) && length(study) == 1L && !is.na(study) &&
    grepl("^[a-z0-9]+_tcga_pan_can_atlas_2018$", study)
}

# Cache versioned source archives independently of the user's queries.
exprArchive <- function(atlas) {
  file <- switch(atlas, gtex = "gtex-v8.gct.gz", immune = "hpa-immune-cell.zip",
                 dev = "brainspan-gencode-v10.zip", cell = "hpa-single-cell-type.zip",
                 dice = "dice-mean-tpm.csv", dice_symbols = "hpa-dice-symbols.zip",
                 toil_phenotype = "toil-2016-09-03-phenotype.tsv.gz",
                 toil_genes = "toil-gencode-v23-genes.tsv",
                 mouse_tumor = "gse281579-tpm.tsv.gz", mouse_immune = "gse109125-vm25-counts.csv.gz",
                 fetal = "gse156793-expression.csv.gz", fetal_detection = "gse156793-detection.csv.gz",
                 fetal_genes = "gse156793-genes.csv.gz")
  overrides <- getOption("genekitr.expr_files")
  if (!is.null(overrides[[atlas]])) return(overrides[[atlas]])
  directory <- file.path(tools::R_user_dir("genekitr", "cache"), "expression")
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  target <- file.path(directory, file)
  if (file.exists(target)) return(target)
  source <- switch(atlas, dice_symbols = exprSource("dice"),
                   toil_phenotype = exprSource("toil"), toil_genes = exprSource("toil"),
                   fetal_genes = exprSource("fetal"), fetal_detection = exprSource("fetal"),
                   exprSource(atlas))
  temporary <- tempfile(tmpdir = directory)
  on.exit(unlink(temporary))
  url <- switch(atlas, dice_symbols = source$annotation_url, fetal_genes = source$annotation_url,
                toil_genes = source$annotation_url, toil_phenotype = source$sample_metadata_url,
                fetal_detection = source$detection_url, source$url)
  bytes <- switch(atlas, dev = 62218535, fetal = 34658175, fetal_detection = 26784791,
                  fetal_genes = 578232, NULL)
  size_note <- if (!is.null(bytes)) paste0(", about ", round(bytes / 1e6, 1L), " MB")
  message("Downloading ", file, " (", source$release, size_note, ") for the first query.")
  if (!is.null(bytes)) {
    exprDownloadRanges(url, temporary, bytes, log_progress = atlas == "dev")
  } else {
    curl::curl_download(url, temporary, quiet = !interactive(),
                        handle = curl::new_handle(connecttimeout = 10, timeout = 120))
  }
  if (atlas %in% c("gtex", "dice", "fetal", "fetal_detection", "fetal_genes",
                   "mouse_tumor", "mouse_immune", "toil_phenotype", "toil_genes")) {
    connection <- if (atlas %in% c("dice", "toil_genes")) file(temporary, open = "rt") else
      gzfile(temporary, open = "rt")
    lines <- if (atlas == "gtex") 3L else 1L
    header <- tryCatch(readLines(connection, n = lines), finally = close(connection))
    expected <- switch(atlas, gtex = "Name\tDescription\t", dice = "gene,",
                       toil_genes = "id\tgene\t", toil_phenotype = "sample\tdetailed_category\t",
                       mouse_tumor = "GeneID\tgene_short_name\t", mouse_immune = "GeneSymbol,",
                       fetal_genes = "gene_id,gene_type,gene_short_name", "RowID,")
    valid <- length(header) == lines && startsWith(header[lines], expected)
  } else {
    members <- utils::unzip(temporary, list = TRUE)$Name
    expected <- switch(atlas, immune = "rna_immune_cell.tsv", cell = "rna_single_cell_type.tsv",
                       dice_symbols = "rna_immune_cell_schmiedel.tsv",
                       dev = c("rows_metadata.csv", "columns_metadata.csv", "expression_matrix.csv"))
    valid <- all(expected %in% members)
  }
  if (!valid) stop("Expression reference has an unexpected file format.", call. = FALSE)
  if (!file.rename(temporary, target) && !file.exists(target)) {
    stop("Could not save the expression reference.", call. = FALSE)
  }
  target
}

exprDownloadRanges <- function(url, path, size, log_progress = FALSE) {
  block <- 4000000
  stream <- file(path, "wb")
  on.exit(close(stream))
  if (interactive() && size > block) {
    progress <- utils::txtProgressBar(max = size, style = 3L)
    on.exit(close(progress), add = TRUE)
  } else {
    progress <- NULL
  }
  for (start in seq(0, size - 1, by = block)) {
    end <- min(start + block, size) - 1
    range <- sprintf("%.0f-%.0f", start, end)
    request <- curl::new_handle(range = range, connecttimeout = 10, timeout = 45)
    for (attempt in seq_len(3L)) {
      response <- tryCatch(curl::curl_fetch_memory(
        paste0(url, "?genekitr_range=", sprintf("%.0f", start)), handle = request),
        error = function(e) NULL)
      if (!is.null(response) && response$status_code == 206L &&
          length(response$content) == end - start + 1 &&
          grepl(paste0("content-range: bytes ", range, "/", sprintf("%.0f", size)),
                tolower(rawToChar(response$headers)), fixed = TRUE)) break
      response <- NULL
    }
    if (is.null(response)) stop("Could not download expression archive bytes ", range, ".", call. = FALSE)
    writeBin(response$content, stream)
    downloaded <- end + 1
    if (!is.null(progress)) {
      utils::setTxtProgressBar(progress, downloaded)
    } else if (log_progress && floor(4 * downloaded / size) > floor(4 * start / size)) {
      message("BrainSpan download: ", floor(100 * downloaded / size), "% (",
              round(downloaded / 1e6, 1L), " of ", round(size / 1e6, 1L), " MB).")
    }
  }
}

exprGeneKey <- function(id) {
  sub("^(ENS(?:MUS)?G[0-9]+)\\.[0-9]+$", "\\1", toupper(trimws(id)), perl = TRUE)
}

# Match each input to one canonical gene. Repeated atlas rows for that gene
# represent different tissues, cell types or stages.
exprMatches <- function(ids, ensembl, symbol, entrez = NULL) {
  keys <- exprGeneKey(ids)
  stable <- exprGeneKey(ensembl)
  labels <- toupper(symbol)
  by_symbol <- split(seq_along(labels), labels)
  by_stable <- split(seq_along(stable), stable)
  by_entrez <- if (length(entrez)) split(seq_along(entrez), as.character(entrez)) else list()
  lapply(keys, function(key) {
    if (is.na(key) || !nzchar(key)) return(integer())
    rows <- if (grepl("^ENS(MUS)?G[0-9]+$", key)) by_stable[[key]] else if (grepl("^[0-9]+$", key)) {
      by_entrez[[key]]
    } else by_symbol[[key]]
    if (length(unique(stable[rows])) != 1L) return(integer())
    rows
  })
}

exprRows <- function(row, id, gene, group, value, stage = NA_character_,
                     q25 = NA_real_, q75 = NA_real_, n = NA_integer_, donors = NA_integer_) {
  count <- length(value)
  data.frame(input_row = rep_len(row, count), input_id = rep_len(id, count),
             gene = rep_len(gene, count), group = rep_len(group, count), stage = rep_len(stage, count),
             expression = value, q25 = rep_len(q25, count),
             q75 = rep_len(q75, count), n = rep_len(n, count), donors = rep_len(donors, count))
}

exprGtex <- function(ids) {
  fi <- gzfile(exprArchive("gtex"), open = "rt")
  on.exit(close(fi))
  table <- utils::read.delim(fi, skip = 2L, check.names = FALSE, quote = "")
  hits <- exprMatches(ids, table$Name, table$Description)
  columns <- seq.int(3L, ncol(table))
  dplyr::bind_rows(lapply(which(lengths(hits) > 0L), function(i) {
    row <- hits[[i]][1L]
    exprRows(i, ids[i], table$Description[row], names(table)[columns],
             as.numeric(table[row, columns]))
  }))
}

exprImmune <- function(ids) {
  fi <- unz(exprArchive("immune"), "rna_immune_cell.tsv", open = "r")
  on.exit(close(fi))
  table <- utils::read.delim(fi, check.names = FALSE, quote = "")
  hits <- exprMatches(ids, table$Gene, table[["Gene name"]])
  dplyr::bind_rows(lapply(which(lengths(hits) > 0L), function(i) {
    rows <- hits[[i]]
    exprRows(i, ids[i], table[["Gene name"]][rows], table[["Immune cell"]][rows],
             table$nTPM[rows])
  }))
}

exprSummary <- function(values, groups, donors, row, id, gene, stages = NULL,
                        sample_types = NULL) {
  if (is.null(stages)) stages <- rep(NA_character_, length(values))
  keep <- is.finite(values) & !is.na(groups)
  keys <- paste(groups, stages, sep = "\r")
  if (!is.null(sample_types)) keys <- paste(keys, sample_types, sep = "\r")
  rows <- split(which(keep), keys[keep])
  if (!length(rows)) return(data.frame())
  first <- unname(vapply(rows, `[`, integer(1L), 1L))
  count <- lengths(rows, use.names = FALSE)
  # A group with one observation has the same median and quartiles.
  quartiles <- matrix(rep(values[first], each = 3L), nrow = 3L)
  multiple <- count > 1L
  if (any(multiple)) {
    quartiles[, multiple] <- vapply(rows[multiple], function(i) {
      stats::quantile(values[i], c(0.25, 0.5, 0.75), names = FALSE)
    }, numeric(3L))
  }
  n_donors <- if (all(is.na(donors))) {
    rep(NA_integer_, length(rows))
  } else {
    unname(vapply(rows, function(i) {
      n <- length(unique(donors[i][!is.na(donors[i])]))
      if (n) n else NA_integer_
    }, integer(1L)))
  }
  summary <- exprRows(row, id, gene, groups[first], quartiles[2L, ], stages[first],
                      quartiles[1L, ], quartiles[3L, ], count, n_donors)
  if (!is.null(sample_types)) summary$sample_type <- sample_types[first]
  summary
}

exprBrainSpan <- function(ids) {
  has_override <- !is.null(getOption("genekitr.expr_files")[["dev"]])
  index <- getOption("genekitr.brainspan_index", if (!has_override) brainSpanPublicIndex())
  if (is.null(index) || identical(index, FALSE)) return(exprBrainSpanArchive(ids))
  if (!brainSpanIndexURL(index)) return(exprBrainSpanIndex(ids, index))
  tryCatch(exprBrainSpanIndex(ids, index), error = function(e) {
    message("BrainSpan index unavailable. Using the original archive. ", conditionMessage(e))
    exprBrainSpanArchive(ids)
  })
}

exprBrainSpanArchive <- function(ids) {
  path <- exprArchive("dev")
  read_metadata <- function(name) {
    fi <- unz(path, name, open = "r")
    on.exit(close(fi))
    utils::read.csv(fi)
  }
  genes <- read_metadata("rows_metadata.csv")
  samples <- read_metadata("columns_metadata.csv")
  exprBrainSpanSummary(ids, genes, samples, function(selected) exprBrainSpanRows(path, selected))
}

exprBrainSpanRows <- function(path, selected) {
  fi <- unz(path, "expression_matrix.csv", open = "r")
  on.exit(close(fi))
  result <- list()
  repeat {
    block <- readLines(fi, n = 512L)
    if (!length(block)) break
    row <- as.integer(sub(",.*$", "", block))
    keep <- row %in% selected
    values <- strsplit(block[keep], ",", fixed = TRUE)
    for (j in seq_along(values)) result[[as.character(row[keep][j])]] <- as.numeric(values[[j]][-1L])
    if (length(result) == length(selected)) break
  }
  if (length(result) != length(selected)) stop("BrainSpan expression rows are missing.", call. = FALSE)
  result
}

exprBrainSpanSummary <- function(ids, genes, samples, read_rows,
                               hits = exprMatches(ids, genes$ensembl_gene_id,
                                                  genes$gene_symbol, genes$entrez_id)) {
  selected <- unique(genes$row_num[unlist(hits, use.names = FALSE)])
  if (!length(selected)) return(NULL)
  result <- read_rows(selected)
  dplyr::bind_rows(lapply(which(lengths(hits) > 0L), function(i) {
    j <- hits[[i]][1L]
    values <- result[[as.character(genes$row_num[j])]]
    exprSummary(values[samples$column_num], samples$structure_name, samples$donor_id,
                i, ids[i], genes$gene_symbol[j], stages = samples$age)
  }))
}

exprPortalPost <- function(path, payload, query = NULL) {
  url <- contextQueryURL(paste0("https://www.cbioportal.org/api/", path), query)
  handle <- curl::new_handle(connecttimeout = 5, timeout = 45,
                             postfields = jsonlite::toJSON(payload, auto_unbox = TRUE))
  curl::handle_setheaders(handle, "Content-Type" = "application/json", Accept = "application/json")
  contextJsonResponse(curl::curl_fetch_memory(url, handle = handle))
}

exprTcga <- function(ids, study) {
  key <- exprGeneKey(ids)
  ensembl <- which(grepl("^ENSG[0-9]+$", key))
  for (i in ensembl) {
    gene <- contextGtexGene(key[i])
    key[i] <- if (is.null(gene)) NA_character_ else toupper(gene$geneSymbol)
  }
  type <- ifelse(grepl("^[0-9]+$", key), "ENTREZ_GENE_ID", "HUGO_GENE_SYMBOL")
  valid <- which(!is.na(key) & nzchar(key))
  mapped <- rep(NA_integer_, length(ids))
  symbols <- rep(NA_character_, length(ids))
  for (rows in split(valid, type[valid])) {
    kind <- type[rows[1L]]
    info <- exprPortalPost("genes/fetch", I(unique(key[rows])), c(geneIdType = kind))
    if (is.data.frame(info) && nrow(info)) {
      database_key <- if (kind == "ENTREZ_GENE_ID") as.character(info$entrezGeneId) else
        toupper(info$hugoGeneSymbol)
      found <- match(key[rows], database_key)
      mapped[rows] <- info$entrezGeneId[found]
      symbols[rows] <- info$hugoGeneSymbol[found]
    }
  }
  genes <- unique(mapped[!is.na(mapped)])
  if (!length(genes)) return(NULL)
  profile <- paste0(study, "_rna_seq_v2_mrna")
  samples <- contextJson(paste0("https://www.cbioportal.org/api/studies/", study, "/samples"),
                         c(pageSize = "10000"))
  if (!is.data.frame(samples) || !all(c("sampleId", "sampleType") %in% names(samples))) {
    stop("The selected cBioPortal study has no sample metadata.", call. = FALSE)
  }
  path <- paste0("molecular-profiles/", profile, "/molecular-data/fetch")
  batches <- split(genes, (seq_along(genes) - 1L) %/% 25L)
  table <- dplyr::bind_rows(lapply(batches, function(group) {
    exprPortalPost(path, list(sampleListId = profile, entrezGeneIds = I(group)))
  }))
  if (!nrow(table)) return(NULL)
  table$group <- samples$sampleType[match(table$sampleId, samples$sampleId)]
  table$group[is.na(table$group)] <- "Sample type unavailable"
  by_gene <- split(seq_len(nrow(table)), table$entrezGeneId)
  dplyr::bind_rows(lapply(which(!is.na(mapped)), function(i) {
    rows <- by_gene[[as.character(mapped[i])]]
    exprSummary(table$value[rows], table$group[rows], table$patientId[rows],
                i, ids[i], symbols[i])
  }))
}
