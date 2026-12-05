#' Inspect the evidence for one gene
#'
#' Trace a gene through a \code{cellEnrich()} result and look up expression in
#' public atlases.
#' @param fit Optional result from \code{cellEnrich()}, or a gene ID for a
#'   public-source query.
#' @param gene_id One canonical gene ID in the gene-set namespace for a
#'   supplied \code{fit}. Public queries use a symbol or an ID supported by the
#'   selected atlas.
#' @param atlas One or more atlas names from \code{genExpr()}, such as
#'   \code{"dev"}, \code{"immune"}, \code{"tcga"} or \code{"toil"}.
#' @param study Cancer codes such as \code{"SKCM"} for Xena TCGA or Toil,
#'   or mouse tumor models such as \code{"MC38"}. Supply a full cBioPortal
#'   PanCancer Atlas study ID for sample-level RSEM. For legacy TCGA calls
#'   with omitted study, see Details.
#' @param literature Optional disease or model phrases to pass to
#'   \code{getPubmed(evidence = TRUE)}. Use a symbol or a gene resolved by an atlas.
#' @param tissue GTEx tissue, developmental region or fetal organ, as in
#'   \code{genExpr()}.
#' @param org Species, \code{"human"} or \code{"mouse"}.
#' @param cell Immune or single-cell population, as in \code{genExpr()}.
#' @param links Optional table from \code{genLink()}. Use a gene symbol
#'   from the table to include candidate ranks, contact bins and source.
#'
#' @return A list. For an analysis, \code{coverage} shows which groups have input
#'   evidence, \code{rows} gives the original statistics and \code{pathways} lists the
#'   pathways the gene helped drive. For public queries, \code{atlas} holds each
#'   source's data, unit and lookup status. \code{literature} holds PubMed
#'   evidence when requested.
#'   With \code{links}, \code{regulatory} contains the candidate and contact
#'   rows. \code{sources} records the expression and contact contexts.
#' @details Coverage distinguishes observed rows, unresolved mapping candidates
#'   and genes absent from the input. Check \code{rows} for statistics,
#'   duplicate exclusions and effective background membership. An absent row
#'   gives no information about whether the gene is expressed in that group.
#'   Public sources describe different specimens and measurement scales. The
#'   Unfiltered human GTEx and immune calls retain their original tables.
#'   For the Blood Atlas, those include specificity and reported enriched cells.
#'   With \code{atlas = "tcga"} and omitted \code{study}, the legacy default
#'   is the cBioPortal BRCA profile unless Toil is also requested. Set
#'   \code{study = NULL} for all available Xena TCGA cohorts.
#' @seealso \code{\link{genExpr}()}, \code{\link{cellEnrich}()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#gencontext}{Online function guide}
#' @export
#' @examples
#' \donttest{
#' x <- genContext("TP53", atlas = "gtex")
#' head(x$atlas$gtex$data)
#' genContext("TCF7L2", atlas = "dev", tissue = "hippocampus")
#' genContext("CD274", atlas = "tcga", study = "SKCM")
#' }
genContext <- function(fit = NULL, gene_id, atlas = NULL,
                       study = NULL, literature = NULL, tissue = NULL, org = "human", cell = NULL,
                       links = NULL) {
  if (missing(gene_id) && !is.null(fit) && !is.list(fit)) {
    gene_id <- fit
    fit <- NULL
  }
  if (!(is.character(gene_id) || is.numeric(gene_id)) || is.complex(gene_id) ||
      length(gene_id) != 1L || is.na(gene_id) || !nzchar(trimws(gene_id))) {
    stop("Supply one canonical gene ID.", call. = FALSE)
  }
  gene_id <- trimws(as.character(gene_id))
  provenance <- attr(links, "provenance")
  if (!is.null(links)) {
    if (!is.data.frame(links) ||
        !all(c("query", "element", "chr", "start", "end", "gene", "contact", "priority") %in% names(links)) ||
        length(provenance$assembly) != 1L || !provenance$assembly %in% c("GRCh38", "GRCm39")) {
      stop("Supply a table returned by genLink() in 'links'.", call. = FALSE)
    }
    link_org <- if (provenance$assembly == "GRCh38") "human" else "mouse"
    if (missing(org)) org <- link_org
  }
  org <- match.arg(org, c("human", "mouse"))
  if (!is.null(links) && org != link_org) {
    stop("The species must match the assembly of 'links'.", call. = FALSE)
  }
  if (is.null(fit) && !length(atlas) && !length(literature) && is.null(links)) {
    stop("Supply 'fit', 'links', one or more public datasets in 'atlas', or 'literature'.",
         call. = FALSE)
  }
  if (!length(atlas) && (!is.null(tissue) || !is.null(cell))) {
    stop("Choose an 'atlas' when filtering by 'tissue' or 'cell'.", call. = FALSE)
  }
  result <- if (is.null(fit)) list(gene_id = gene_id) else cellGeneContext(fit, gene_id)
  if (length(atlas)) {
    if (length(exprIds(gene_id)) != 1L) stop("Supply one gene ID.", call. = FALSE)
    plan <- exprAtlasPlan(atlas, study, tissue, org, cell)
    if (missing(study) && org == "human" && "tcga" %in% plan$atlas && !"toil" %in% plan$atlas) {
      study <- "brca_tcga_pan_can_atlas_2018"
    }
    result$atlas <- stats::setNames(Map(function(label, provider) {
      legacy <- org == "human" &&
        ((label == "gtex" && is.null(tissue)) || (label == "immune" && is.null(cell)) ||
         (label == "tcga" && isExprPortalStudy(study)))
      if (legacy) return(contextAtlas(gene_id, label, study))
      contextExpression(gene_id, label, org,
        study = if (provider %in% c("tcga", "toil", "mouse_tumor")) study,
        tissue = if (label %in% plan$tissue_atlases) tissue,
        cell = if (label %in% plan$cell_atlases) cell)
    }, plan$atlas, plan$providers), plan$atlas)
  }
  if (!is.null(links)) {
    regulatory <- contextLinkEvidence(links, gene_id, provenance)
    result$regulatory <- regulatory$data
    atlases <- lapply(result$atlas, function(a) {
      data.frame(assay = "Expression", source = paste(a$dataset, collapse = ", "),
                 cell = if (is.null(cell)) NA_character_ else paste(cell, collapse = ", "),
                 tissue = if (is.null(tissue)) NA_character_ else paste(tissue, collapse = ", "),
                 assembly = NA_character_, resolution_bp = NA_real_, status = a$status)
    })
    result$sources <- dplyr::bind_rows(c(list(regulatory$source), atlases))
  }
  if (length(literature)) {
    symbols <- unique(unlist(lapply(result$atlas, "[[", "gene"), use.names = FALSE))
    if (length(symbols) > 1L) {
      stop("The atlases resolved different symbols. Query the literature using a verified symbol.",
           call. = FALSE)
    }
    symbol <- if (length(symbols)) symbols else gene_id
    if (grepl("^(ENS[A-Z]*G[0-9]+(\\.[0-9]+)?|[0-9]+)$", symbol)) {
      stop("Use a gene symbol for the literature search.", call. = FALSE)
    }
    result$literature <- tryCatch(
      getPubmed(symbol, literature, evidence = TRUE)[[1L]],
      error = function(e) list(status = "unavailable", message = conditionMessage(e))
    )
  }
  result
}

contextLinkEvidence <- function(links, gene, provenance) {
  key <- c("query", "element", "chr", "start", "end")
  scope <- unique(links[key])
  select <- function(x) {
    if (is.null(x)) return(NULL)
    rows <- x[x$gene == gene & !is.na(x$gene), , drop = FALSE]
    dplyr::semi_join(rows, scope, by = key)
  }
  candidates <- select(links)
  evidence <- select(attr(links, "evidence"))
  alternate <- attr(links, "gencode")
  info <- provenance$contact_info
  if (is.null(info) && identical(provenance$cell, "OPC") && !is.null(provenance$study)) {
    info <- list(cell = "Human fetal neocortex OPC", source = "Human fetal OPC PLAC-seq",
                 resolution_bp = 2000)
  }
  source <- data.frame(assay = "Chromatin contact",
    source = if (is.null(info)) NA_character_ else info$source,
    cell = if (is.null(info)) NA_character_ else info$cell, tissue = NA_character_,
    assembly = provenance$assembly, resolution_bp = if (is.null(info)) NA_real_ else info$resolution_bp,
    status = if (is.null(info)) "unavailable" else "available")
  list(data = list(candidates = candidates, evidence = evidence,
                   gencode = select(alternate), gencode_evidence = select(attr(alternate, "evidence"))),
       source = source)
}

cellGeneContext <- function(fit, gene_id) {
  if (!is.list(fit) || !is.data.frame(fit$row_audit) || !is.data.frame(fit$drivers)) {
    stop("Supply a result from cellEnrich().", call. = FALSE)
  }
  audit <- fit$row_audit
  rows <- audit[audit$gene_id %in% gene_id, , drop = FALSE]
  candidates <- fit$mapping$candidates
  if (!is.null(candidates)) {
    ambiguous <- audit$input_row_id[audit$mapping_status == "ambiguous"]
    candidates <- candidates[candidates$candidate_gene_id == gene_id &
                               candidates$input_row_id %in% ambiguous, , drop = FALSE]
    candidates$group <- audit$group[candidates$input_row_id]
  }
  groups <- unique(audit$group)
  status <- rep("absent_from_input", length(groups))
  status[groups %in% candidates$group] <- "unresolved_candidate"
  status[groups %in% rows$group] <- "observed"
  pathways <- fit$drivers[fit$drivers$gene_id == gene_id, , drop = FALSE]
  terms <- fit$results[c("group", "term_id", "status", "p_adjust", "significant")]
  pathways <- merge(pathways, terms, by = c("group", "term_id"))
  list(gene_id = gene_id,
       coverage = data.frame(group = groups, status = status,
                             in_effective_background =
                               groups %in% rows$group[rows$in_effective_background]),
       rows = rows, mapping = fit$mapping$mapping[rows$input_row_id, , drop = FALSE],
       candidates = candidates, pathways = pathways)
}

#' @rdname genContext
#' @export
geneContext <- genContext
