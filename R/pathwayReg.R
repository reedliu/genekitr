#' Compare pathway genes with perturbation and binding evidence
#'
#' Check whether perturbing a candidate regulator moves the genes of one pathway
#' in the same or opposite direction to the supplied analysis.
#' @param fit An enrichment result supported by \code{pathwayGenes()}.
#' @param term_id Exact pathway ID.
#' @param regulator One regulator gene symbol.
#' @param cell Optional biosample name. The same query is sent to both sources.
#' @param group One group from a grouped enrichment fit. Required when several
#'   groups are present.
#' @param species Use \code{"human"} or \code{"mouse"}.
#' @param symbols Optional named character vector mapping analysis IDs to gene
#'   symbols. Supply it for a pathway in an Ensembl or Entrez ID namespace.
#'   Unmapped genes remain in the coverage table.
#' @param regulation,binding Optional saved full tables from downstream
#'   \code{genReg()} and \code{genBind()}. Use these to rerun offline. Supply
#'   tables from the same species and restrict them to the desired study scope.
#' @return A list with \code{summary} (direction counts by study and biosample),
#'   \code{genes} (pathway coverage), \code{perturbation} (source records,
#'   effect and direction), \code{binding} (ChIP-Atlas experiments), and
#'   \code{provenance} (source versions and query settings).
#' @details Sign comparisons use the original gene effect when available and
#'   the signed ranking score for fits that only have a ranking. Each mapped
#'   gene contributes once to a study/biosample/method summary. Opposite signs
#'   across records for the same gene are counted as mixed. The denominator is
#'   the number of mapped pathway genes with a signed statistic in the input.
#'   The perturbation table contains reported responses at the source cutoff.
#'   A missing row leaves experimental coverage unknown. ChIP-Atlas peaks use
#'   its transcription-start-site window. Cell labels matched after removing
#'   spaces and punctuation connect the two evidence tables. Review the study,
#'   perturbation method, and biological context before interpreting agreement.
#'   Counts are descriptive and can include studies with shared samples.
#' @seealso \code{pathwayGenes()}, \code{regEvidence()}, \code{plotPathwayReg()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/enrichment.html#pathwayreg}{Online function guide}
#' @export
#' @examples
#' \dontrun{
#' data("geneList", package = "genekitr")
#' x <- genGSEA(sort(geneList, decreasing = TRUE), geneset::getKEGG("hsa"), set_seed = TRUE)
#' ids <- pathwayGenes(x, "hsa04110")$gene_id
#' map <- transId(ids, "symbol", org = "human", unique = TRUE)
#' z <- pathwayReg(x, "hsa04110", "TP53", cell = "HCT 116",
#'                 symbols = setNames(map$symbol, map$input_id))
#' z$summary
#' }
pathwayReg <- function(fit, term_id, regulator, cell = NULL, group = NULL,
                       species = c("human", "mouse"), symbols = NULL,
                       regulation = NULL, binding = NULL) {
  species <- match.arg(species)
  regulator <- bindSymbols(regulator, "regulator")
  if (length(regulator) != 1L) stop("Supply one regulator gene symbol.", call. = FALSE)
  if (!is.null(cell) &&
      (!is.character(cell) || length(cell) != 1L || is.na(cell) || !nzchar(trimws(cell)))) {
    stop("Supply one biosample name.", call. = FALSE)
  }
  genes <- pathwayGenes(fit, term_id, group = group)
  if (length(unique(genes$group)) != 1L) {
    stop("Choose one analysis group in 'group'.", choiceExamples(genes$group), call. = FALSE)
  }
  if (anyDuplicated(genes$gene_id)) genes <- genes[!duplicated(genes$gene_id), , drop = FALSE]
  reference <- if ("log2fc" %in% names(genes)) "log2fc" else "score"
  if (!reference %in% names(genes)) {
    stop("Use an enrichment result with signed gene statistics.", call. = FALSE)
  }
  if (is.null(symbols)) {
    if (any(grepl("^[0-9]+$|^ENS[A-Z]*G[0-9]+", genes$gene_id, ignore.case = TRUE))) {
      stop("Supply a named ID-to-symbol vector in 'symbols'.", call. = FALSE)
    }
    genes$symbol <- genes$gene_id
  } else {
    if (!is.character(symbols) || is.null(names(symbols)) || anyNA(names(symbols)) ||
        anyDuplicated(names(symbols))) {
      stop("Supply 'symbols' as a character vector with one value per analysis ID.", call. = FALSE)
    }
    genes$symbol <- unname(symbols[genes$gene_id])
  }
  mapped <- which(!is.na(genes$symbol) & nzchar(trimws(genes$symbol)))
  genes$symbol <- trimws(genes$symbol)
  if (anyDuplicated(toupper(genes$symbol[mapped]))) {
    stop("Resolve duplicate symbols before comparing a pathway with the evidence.", call. = FALSE)
  }
  signed <- mapped[genes$in_analysis[mapped] &
                     is.finite(genes[[reference]][mapped]) & genes[[reference]][mapped] != 0]
  genes$in_comparison <- seq_len(nrow(genes)) %in% signed
  if (!length(signed)) stop("The pathway has no mapped genes with a signed input statistic.", call. = FALSE)
  targets <- genes$symbol[signed]
  out <- list(regulation = NULL, binding = NULL)
  problems <- list()
  if (is.null(regulation)) {
    regulation <- tryCatch(genReg(regulator, cell = cell, output = "full",
                                  direction = "downstream", species = species),
                           error = function(e) {
                             problems$regulation <<- conditionMessage(e)
                             NULL
                           })
  }
  if (is.null(binding)) {
    binding <- tryCatch(genBind(regulator, target = targets, cell = cell,
                               output = "full", species = species),
                        error = function(e) {
                          problems$binding <<- conditionMessage(e)
                          NULL
                        })
  }
  if (!is.null(regulation)) {
    info <- attr(regulation, "provenance", exact = TRUE)
    fields <- c("gene", "regulator", "log2fc", "padj", "metadata")
    if (!is.data.frame(regulation) || !all(fields %in% names(regulation)) ||
        !identical(info$direction, "downstream") ||
        (!is.null(info$species) && info$species != species)) {
      stop("Supply a downstream genReg() full table for the requested species.", call. = FALSE)
    }
    if (nrow(regulation) && !all(toupper(regulation$regulator) == toupper(regulator))) {
      stop("The saved perturbation result must use the requested regulator.", call. = FALSE)
    }
    out$regulation <- info
    problems$regulation <- attr(regulation, "problems", exact = TRUE)
  }
  if (!is.null(binding)) {
    info <- attr(binding, "provenance", exact = TRUE)
    assembly <- if (species == "human") "hg38" else "mm10"
    if (!is.data.frame(binding) ||
        !all(c("regulator", "target", "cell", "accession", "score") %in% names(binding)) ||
        !identical(info$assembly, assembly) ||
        (nrow(binding) && !all(toupper(binding$regulator) == toupper(regulator)))) {
      stop("Supply a genBind() full table for the requested regulator and species.", call. = FALSE)
    }
    out$binding <- info
    binding <- binding[which(toupper(binding$target) %in% toupper(targets)), , drop = FALSE]
    if (!is.null(cell)) binding <- binding[which(biosampleKey(binding$cell) == biosampleKey(cell)), , drop = FALSE]
  }
  summary <- data.frame()
  observations <- data.frame()
  if (NROW(regulation)) {
    hit <- match(toupper(regulation$gene), toupper(targets))
    records <- regulation[which(!is.na(hit)), , drop = FALSE]
    rows <- signed[stats::na.omit(hit)]
    observations <- data.frame(gene_id = genes$gene_id[rows], gene = genes$symbol[rows],
                               observed = genes[[reference]][rows],
                               perturbation_log2fc = records$log2fc, padj = records$padj)
    for (field in c("source", "dataset", "accession", "pmid", "cell", "method",
                    "study_group", "accession_url")) {
      observations[[field]] <- regStudyField(records, field)
    }
    if (!is.null(cell)) observations <- observations[which(biosampleKey(observations$cell) == biosampleKey(cell)), , drop = FALSE]
    observations$study <- dplyr::coalesce(observations$accession, observations$dataset,
                                           observations$pmid, "Unresolved study")
    effect <- observations$perturbation_log2fc
    observations$direction <- ifelse(!is.finite(effect) | effect == 0, "unavailable",
                                      ifelse(sign(effect) == sign(observations$observed), "same", "opposite"))
    if (!is.null(binding)) {
      key <- function(gene, context) paste(toupper(gene), biosampleKey(context))
      bind_key <- key(binding$target, binding$cell)
      reg_key <- key(observations$gene, observations$cell)
      observations$binding_peak <- ifelse(!is.na(observations$cell) & reg_key %in% bind_key,
                                           reg_key %in% bind_key[binding$score > 0], NA)
    }
    if (nrow(observations)) {
      summarized <- dplyr::group_by(observations, .data$source, .data$study, .data$cell,
                                    .data$method, .data$gene_id)
      summarized <- dplyr::summarise(summarized, has_same = any(.data$direction == "same"),
                                      has_opposite = any(.data$direction == "opposite"), .groups = "drop_last")
      summary <- dplyr::summarise(summarized, same = sum(.data$has_same & !.data$has_opposite),
                         opposite = sum(.data$has_opposite & !.data$has_same),
                         mixed = sum(.data$has_same & .data$has_opposite),
                         unavailable = sum(!.data$has_same & !.data$has_opposite),
                         genes = dplyr::n(), .groups = "drop")
      summary$input_genes <- length(signed)
      summary <- as.data.frame(summary[order(-summary$genes, summary$study), , drop = FALSE])
    }
  }
  genes$perturbation_reported <- ifelse(genes$gene_id %in% observations$gene_id, TRUE,
    ifelse(genes$in_comparison & !is.null(regulation) & is.null(problems$regulation), FALSE, NA))
  genes$binding_reported <- ifelse(toupper(genes$symbol) %in% toupper(binding$target),
    toupper(genes$symbol) %in% toupper(binding$target[binding$score > 0]), NA)
  out$input <- attr(genes, "provenance", exact = TRUE)
  out$query <- list(term = term_id, group = unique(genes$group), regulator = regulator,
                    cell = cell, species = species, statistic = reference)
  if (length(problems)) message("Some source data were unavailable. See $problems.")
  list(summary = summary, genes = genes, perturbation = observations,
       binding = binding, provenance = out, problems = problems)
}
