#' Inspect evidence for candidate genes
#'
#' Trace genes from an enrichment result and look up expression in public atlases.
#' @param fit Optional enrichment result supported by \code{pathwayGenes()}.
#'   Use \code{term_id} to select a pathway. For \code{cellEnrich()}, a gene
#'   can also be traced across pathways. A gene ID can be supplied in place
#'   of \code{fit} for a public-source query.
#' @param gene_id One or more gene symbols, aliases, Entrez IDs, Ensembl gene
#'   IDs or UniProt accessions. With \code{fit}, use its canonical gene IDs.
#'   With \code{term_id}, omitting this argument selects the ORA hits or GSEA
#'   leading-edge genes from the selected groups.
#' @param atlas One or more atlas names from \code{genExpr()}, such as
#'   \code{"dev"}, \code{"immune"}, \code{"tcga"} or \code{"toil"}.
#'   A gene-only query uses GTEx for human or the immune atlas for mouse.
#'   A study, tissue or cell filter can select a matching default atlas.
#' @param study Cancer codes such as \code{"SKCM"} for Xena TCGA or Toil,
#'   or mouse tumor models such as \code{"MC38"}. Supply a full cBioPortal
#'   PanCancer Atlas study ID for sample-level RSEM. For legacy TCGA calls
#'   with omitted study, see Details. Browse human names or codes with
#'   \code{listStudies()}, or mouse models with \code{listStudies(source = "mouse_tumor")}.
#' @param literature Optional disease or model phrases to pass to
#'   \code{genekitrAgent::getPubmed(evidence = TRUE)} after loading \pkg{genekitrAgent}. Use a symbol or a gene resolved by an atlas.
#' @param tissue GTEx tissue, developmental region or fetal organ, as in
#'   \code{genExpr()}.
#' @param org Species for public queries, \code{"human"} or \code{"mouse"}.
#'   A recorded human or mouse annotation in the pathway fit supplies the
#'   default when available.
#' @param cell Immune or single-cell population, as in \code{genExpr()}.
#' @param links Optional table from \code{genLink()}. Use a gene symbol
#'   from the table to include candidate ranks, contact bins and source.
#' @param variants Optional sample table from \code{genMut()}. Use the symbol
#'   of the gene queried for variants or measured for RNA or copy number.
#' @param protein Optional sample table from \code{genProt()} for a CPTAC study.
#' @param term_id Optional exact pathway ID from the enrichment result.
#' @param group Optional group names for pathway tracing. By default, include
#'   all groups for the selected pathway.
#'
#' @return A list. For an analysis, \code{coverage} shows which groups have input
#'   evidence, \code{rows} gives the original statistics and \code{pathways} lists the
#'   pathways the gene helped drive. For public queries, \code{atlas} holds each
#'   source's data, unit and lookup status. \code{literature} holds PubMed
#'   evidence when requested.
#'   With \code{links}, \code{regulatory} contains the candidate and contact
#'   rows. \code{sources} records the expression and contact contexts.
#'   \code{evidence} is a data frame of sources, matching basis, coverage and
#'   source URLs where available. Printing the result previews the table.
#'   \code{variants} and \code{protein} retain selected sample rows and provenance.
#'   \code{mapping} records identifier resolution. For multiple inputs,
#'   \code{evidence} includes the input and gene, and \code{genes} contains
#'   the individual results keyed by resolved gene. When a source fails,
#'   \code{problems} lists the affected inputs, source, message and next step.
#'   Run \code{retryContext(x)} to retry unavailable atlases and PubMed queries
#'   and update the original result.
#'   For a selected term, \code{pathway_genes} records contribution, membership
#'   and ranking where available. \code{pathway_results} reports the pathway
#'   statistics and effective background or ranking size by group. \code{analysis_ids}
#'   records the original inputs when the fit preserves that audit. Use
#'   \code{exportXlsx()} to share these tables with the source evidence.
#' @details Coverage distinguishes observed rows, unresolved mapping candidates
#'   and genes absent from the input. Cell types skipped by \code{cellDE()}
#'   retain their skip status. Check \code{rows} for statistics,
#'   duplicate exclusions and effective background membership. An absent row
#'   gives no information about whether the gene is expressed in that group.
#'   Public sources describe different specimens and measurement scales. The
#'   Unfiltered human GTEx and immune calls retain their original tables.
#'   Successful unfiltered GTEx v8 results are reused from the local cache for
#'   up to 24 hours. The result retains the original retrieval time.
#'   Set \code{options(genekitr.gtex_cache = FALSE)} to query GTEx directly.
#'   For the Blood Atlas, those include specificity and reported enriched cells.
#'   With \code{atlas = "tcga"} and omitted \code{study}, the legacy default
#'   is the cBioPortal BRCA profile unless Toil is also requested. Set
#'   \code{study = NULL} for all available Xena TCGA cohorts.
#'   For sample-level rows, \code{n} counts samples with the indicated assays
#'   in the same row and \code{total} counts the input samples of that type.
#'   Atlas rows and contact anchors have separate evidence and no sample count.
#'   Ambiguous IDs are listed in \code{mapping} and skipped. Sources can report
#'   no matching record, unavailable data, or zero complete assay pairs.
#' @seealso \code{\link{genExpr}()}, \code{\link{pathwayGenes}()}, \code{\link{cellEnrich}()}
#'   \cr
#'   \href{https://github.com/reedliu/genekitr/blob/v2.0.0/docs/v2/GENE_CONTEXT.md}{V2 workflow guide}
#' @export
#' @examples
#' \dontrun{
#' x <- genContext("TP53", atlas = "gtex")
#' x
#' head(x$atlas$gtex$data)
#' genContext("TCF7L2", atlas = "dev", tissue = "hippocampus")
#' genContext("CD274", atlas = "tcga", study = "SKCM")
#' x <- genMut("JAK1", expr = "CD274", meth = "cg02823866", cna = "CD274")
#' genContext("CD274", variants = x)$evidence
#' genContext(c("cd274", "672"), atlas = "gtex", tissue = "Liver")$evidence
#' }
genContext <- function(fit = NULL, gene_id, atlas = NULL,
                       study = NULL, literature = NULL, tissue = NULL, org = "human", cell = NULL,
                       links = NULL, variants = NULL, protein = NULL,
                       term_id = NULL, group = NULL) {
  if (is.null(term_id) && missing(gene_id) && !is.null(fit) && !is.list(fit)) {
    gene_id <- fit
    fit <- NULL
  }
  if (!is.null(group) && is.null(term_id)) stop("Supply 'term_id' to select pathway groups.", call. = FALSE)
  if (is.null(term_id) && !is.null(fit) && (!is.list(fit) || !is.data.frame(fit$row_audit))) {
    stop("Supply 'term_id' to trace genes in this enrichment result.", call. = FALSE)
  }
  if ((missing(gene_id) && is.null(term_id)) ||
      (!missing(gene_id) && is.complex(gene_id))) {
    stop("Supply one or more gene IDs.", call. = FALSE)
  }
  ids <- if (!missing(gene_id)) exprIds(gene_id)
  pathway <- NULL
  species <- NULL
  if (!is.null(term_id)) {
    pathway <- contextPathway(fit, term_id, ids, group)
    ids <- unique(pathway$pathway_genes$gene_id)
    species <- contextPathwaySpecies(pathway$provenance$organism)
    if (missing(org) && isTRUE(species %in% c("human", "mouse"))) org <- species
  }
  query_fit <- if (is.null(pathway)) fit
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
  if (is.null(fit) && is.null(atlas) && !length(literature) && is.null(links) &&
      is.null(variants) && is.null(protein)) {
    atlas <- if (org == "human") "gtex" else "immune"
    if (!is.null(study)) {
      atlas <- if (org == "human") "tcga" else "tumor"
    } else if (!is.null(tissue) && !is.null(cell) && org == "human") {
      atlas <- "fetal"
    } else if (!is.null(tissue)) {
      atlas <- if (org == "human") "gtex" else "dev"
    } else if (!is.null(cell) && org == "human") {
      atlas <- "cell"
    }
  }
  if (!length(atlas) && (!is.null(tissue) || !is.null(cell))) {
    stop("Choose an 'atlas' when filtering by 'tissue' or 'cell'.", call. = FALSE)
  }
  has_sources <- length(atlas) || length(literature) || !is.null(links) ||
    !is.null(variants) || !is.null(protein)
  if (has_sources && !is.null(species) && species != org) {
    stop("Public evidence sources must match the human or mouse organism of the enrichment fit.",
         call. = FALSE)
  }
  contextSampleInput(variants, org, "variants")
  contextSampleInput(protein, org, "protein")
  if (org == "human" && !is.null(study) && any(atlas %in% c("tcga", "toil", "tumor"))) {
    study <- studyCodes(study)
  }
  plan <- if (length(atlas)) exprAtlasPlan(atlas, study, tissue, org, cell)
  if (missing(study) && org == "human" && "tcga" %in% plan$atlas && !"toil" %in% plan$atlas) {
    study <- "brca_tcga_pan_can_atlas_2018"
  }
  mapping_fit <- if (is.null(pathway) || !has_sources) fit
  mapping <- contextMapGenes(ids, mapping_fit, links, variants, protein, org)
  query_genes <- mapping$gene
  # Atlas-specific identifiers can still be checked directly against that source.
  fallback <- is.na(query_genes) & mapping$status %in% c("unmatched", "reference_unavailable") &
    (length(plan$atlas) > 0L || (length(ids) == 1L && length(literature) > 0L))
  query_genes[fallback] <- ids[fallback]
  targets <- unique(query_genes[!is.na(query_genes)])
  atlases <- contextAtlases(targets, plan, org, study, tissue, cell)
  results <- stats::setNames(lapply(seq_along(targets), function(i) {
    contextOne(targets[i], query_fit, atlases[[i]], literature, study, tissue, cell, links, variants,
               protein, plan)
  }), targets)
  for (i in which(fallback)) {
    symbols <- unique(unlist(lapply(results[[ids[i]]]$atlas, "[[", "gene"), use.names = FALSE))
    if (length(symbols) == 1L) {
      mapping$gene[i] <- symbols
      mapping$status[i] <- "source_match"
    }
  }
  if (length(ids) == 1L) {
    result <- if (length(results)) results[[1L]] else list(gene_id = ids)
    result$mapping <- mapping
    if (!length(results)) result$evidence <- contextIdEvidence(mapping$status)
  } else {
    evidence <- dplyr::bind_rows(lapply(seq_along(ids), function(i) {
      key <- query_genes[i]
      rows <- if (!is.na(key)) results[[key]]$evidence
      if (fallback[i] && is.na(mapping$gene[i])) {
        rows <- dplyr::bind_rows(contextIdEvidence(mapping$status[i]), rows)
      }
      if (!NROW(rows)) rows <- contextIdEvidence(mapping$status[i])
      data.frame(input_id = ids[i], gene = mapping$gene[i], rows)
    }))
    first <- match(targets, query_genes)
    names(results) <- ifelse(is.na(mapping$gene[first]), targets, mapping$gene[first])
    result <- list(mapping = mapping, evidence = evidence, genes = results[!duplicated(names(results))])
  }
  problems <- dplyr::bind_rows(lapply(seq_along(ids), function(i) {
    key <- query_genes[i]
    gene_result <- if (!is.na(key)) results[[match(key, targets)]]
    contextProblems(ids[i], mapping$gene[i], gene_result, mapping$status[i],
                    attr(mapping, "annotation_error"))
  }))
  if (nrow(problems)) result$problems <- problems
  attr(result, "provenance") <- list(organism = org, annotation = attr(mapping, "annotation_version"),
    software = list(genekitr = as.character(utils::packageVersion("genekitr")), R = as.character(getRversion())))
  if (!is.null(pathway)) {
    fields <- c("pathway_genes", "pathway_results", "analysis_ids")
    result[fields] <- pathway[fields]
    attr(result, "provenance")$enrichment <- pathway$provenance
  }
  attr(result, "request") <- list(plan = plan, study = study, tissue = tissue,
                                  cell = cell, literature = literature)
  structure(result, class = c("genekitr_context", "list"))
}

contextIdEvidence <- function(status) {
  label <- switch(status, ambiguous = "Ambiguous gene ID", unmatched = "Unmatched gene ID",
    reference_unavailable = "Annotation unavailable", missing_input = "Missing gene ID",
    non_gene_id = "Expected a gene ID",
    input_namespace = "Analysis ID retained",
    "See gene details")
  contextEvidenceRow("Gene ID", NA_character_, "Identifier mapping", status = label)
}

contextProblems <- function(id, gene, result, mapping_status, annotation_error) {
  issue <- function(source, message, action) {
    data.frame(input_id = id, gene = gene, source = source,
               message = message %||% "The source did not return an error detail.", action = action)
  }
  atlas <- lapply(names(result$atlas), function(source) {
    item <- result$atlas[[source]]
    if (identical(item$status, "unavailable")) {
      issue(source, item$message, "Check the source message and rerun with this atlas.")
    }
  })
  annotation <- if (mapping_status == "reference_unavailable") {
    issue("Gene annotation", annotation_error, "Retry the ID or use a verified gene symbol.")
  }
  literature <- if (identical(result$literature$status, "unavailable")) {
    issue("PubMed", result$literature$message,
          result$literature$action %||% "Retry the literature query.")
  }
  dplyr::bind_rows(c(atlas, list(annotation, literature)))
}

contextOne <- function(gene_id, fit, atlas, literature, study, tissue, cell, links, variants, protein, plan) {
  result <- if (is.null(fit)) list(gene_id = gene_id) else cellGeneContext(fit, gene_id)
  variant_rows <- contextSamples(variants, gene_id, "variants")
  protein_rows <- contextSamples(protein, gene_id, "protein")
  result$variants <- variant_rows$data
  result$protein <- protein_rows$data
  contact_summary <- NULL
  result$atlas <- atlas
  if (!is.null(links)) {
    provenance <- attr(links, "provenance")
    regulatory <- contextLinkEvidence(links, gene_id, provenance)
    result$regulatory <- regulatory$data
    attr(result$regulatory, "provenance") <- c(list(assembly = provenance$assembly, study = provenance$study),
                                                provenance$contact_info)
    result$sources <- regulatory$source
    contact_summary <- contextEvidenceRow("Chromatin contact", regulatory$source$source,
      "Genomic coordinates", regulatory$source$cell,
      status = if (regulatory$source$status == "unavailable") "Unavailable" else
        if (NROW(regulatory$data$evidence)) "Recorded" else "No record",
      source_url = regulatory$source$source_url)
  }
  if (length(literature)) result$literature <- contextLiterature(gene_id, atlas, literature)
  result$evidence <- dplyr::bind_rows(variant_rows$evidence, protein_rows$evidence, contact_summary)
  contextOnlineEvidence(result, plan, study, tissue, cell, literature)
}

contextLiterature <- function(gene_id, atlas, literature) {
  symbols <- unique(unlist(lapply(atlas, "[[", "gene"), use.names = FALSE))
  symbol <- if (length(symbols) == 1L) symbols else gene_id
  if (length(symbols) > 1L || grepl("^(ENS[A-Z]*G[0-9]+(\\.[0-9]+)?|[0-9]+)$", symbol)) {
    return(list(status = "unavailable", message = "PubMed needs a verified gene symbol.",
                action = "Provide a verified symbol and rerun the literature query."))
  }
  if (!"genekitrAgent" %in% loadedNamespaces()) {
    return(list(status = "unavailable", message = "PubMed searches are provided by genekitrAgent.",
                action = "Load genekitrAgent and rerun the literature query."))
  }
  search <- getExportedValue("genekitrAgent", "getPubmed")
  tryCatch(search(symbol, literature, evidence = TRUE)[[1L]],
           error = function(e) list(status = "unavailable", message = conditionMessage(e)))
}

contextOnlineEvidence <- function(result, plan, study, tissue, cell, literature) {
  if (!is.null(result$sources)) {
    atlases <- lapply(names(result$atlas), function(label) {
      a <- result$atlas[[label]]
      data.frame(assay = "Expression", source = paste(a$dataset, collapse = ", "),
                 source_url = a$url %||% NA_character_,
                 cell = if (label %in% plan$cell_atlases && length(cell)) paste(cell, collapse = ", ") else NA_character_,
                 tissue = if (label %in% plan$tissue_atlases && length(tissue)) paste(tissue, collapse = ", ") else NA_character_,
                 assembly = NA_character_, resolution_bp = NA_real_, status = a$status %||% "unknown")
    })
    result$sources <- dplyr::bind_rows(c(list(result$sources[result$sources$assay != "Expression", ]), atlases))
  }
  atlas_summary <- lapply(names(result$atlas), function(label) {
    a <- result$atlas[[label]]
    contextEvidenceRow("RNA", a$dataset %||% a$source, "Separate query",
      c(if (label %in% c("tcga", "tumor", "toil") && !isExprPortalStudy(study)) study,
        if (label %in% plan$tissue_atlases) tissue,
        if (label %in% plan$cell_atlases) cell),
      status = switch(a$status %||% "unknown", available = "Available",
                      unavailable = "Unavailable", not_found = "No record", "Unknown"),
      source_url = a$url)
  })
  literature_summary <- NULL
  if (length(result$literature)) {
    record <- result$literature
    query <- record$query[["filtered"]]
    hits <- record$summary$filtered_hits
    status <- if (identical(record$status, "unavailable")) "Unavailable" else
      if (length(hits) && is.finite(hits) && hits == 0L) "No record" else "Available"
    url <- if (length(query)) contextQueryURL("https://pubmed.ncbi.nlm.nih.gov/", c(term = query))
    literature_summary <- contextEvidenceRow("Literature", "PubMed", "Literature search",
      literature, status = status, source_url = url)
  }
  retained <- result$evidence
  if (NROW(retained)) retained <- retained[!retained$basis %in% c("Separate query", "Literature search"), ]
  evidence <- dplyr::bind_rows(retained, atlas_summary, literature_summary)
  result$evidence <- if (nrow(evidence)) evidence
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
  alternate_evidence <- select(attr(alternate, "evidence"))
  shared <- dplyr::bind_rows(
    contextSharedContacts(attr(links, "evidence"), evidence, "RefSeq"),
    contextSharedContacts(attr(alternate, "evidence"), alternate_evidence, "GENCODE")
  )
  models <- attr(alternate, "model_matches")
  if (NROW(models)) {
    relevant <- unique(dplyr::bind_rows(candidates[c("query", "gene")],
      select(alternate)[c("query", "gene")], if (nrow(shared)) shared[c("query", "gene")]))
    models <- dplyr::semi_join(models, relevant, by = c("query", "refseq_gene" = "gene"))
  }
  info <- provenance$contact_info
  if (is.null(info) && identical(provenance$cell, "OPC") && !is.null(provenance$study)) {
    info <- list(cell = "Human fetal neocortex OPC", source = "Human fetal OPC PLAC-seq",
                 resolution_bp = 2000, source_url = paste0("https://doi.org/", provenance$study))
  }
  source <- data.frame(assay = "Chromatin contact",
    source = if (is.null(info)) NA_character_ else info$source,
    source_url = info$source_url %||% NA_character_,
    cell = if (is.null(info)) NA_character_ else info$cell, tissue = NA_character_,
    assembly = provenance$assembly, resolution_bp = if (is.null(info)) NA_real_ else info$resolution_bp,
    status = if (is.null(info)) "unavailable" else "available")
  list(data = list(candidates = candidates, evidence = evidence,
                   gencode = select(alternate), gencode_evidence = alternate_evidence,
                   shared = if (nrow(shared)) shared, models = if (NROW(models)) models),
       source = source)
}

contextSharedContacts <- function(all_evidence, focal, annotation) {
  if (!NROW(focal) || !any(focal$shared_contact %in% TRUE)) return(NULL)
  key <- c("query", "element", "chr", "start", "end", "contact_start", "contact_end",
           "promoter_start", "promoter_end", "contact_source")
  focal <- focal[focal$shared_contact %in% TRUE, , drop = FALSE]
  partners <- all_evidence[!all_evidence$gene %in% focal$gene, , drop = FALSE]
  partners <- dplyr::semi_join(partners, focal, by = key)
  partners <- unique(partners[c(key, "gene")])
  partners$annotation <- rep(annotation, nrow(partners))
  partners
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
  coverage <- fit$metadata$cell_enrichment$de_coverage
  skipped <- coverage[coverage$status != "tested", , drop = FALSE]
  groups <- unique(c(audit$group, skipped$group))
  status <- rep("absent_from_input", length(groups))
  status[match(skipped$group, groups)] <- skipped$status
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
