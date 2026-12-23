# Source this file, then run run_de_enrichment() as shown in the guide.
run_de_enrichment <- function(csv, sets, output, format, scope, contrast,
                              organism, id_type, id_col = 1L,
                              direction = "up", p_cutoff = 0.05,
                              effect_cutoff = 0, min_size = 10L, max_size = 500L,
                              annotation = basename(sets)) {
  if (!identical(scope, "all_tested")) {
    stop("Re-export the complete DE table before significance filtering. The selected rows alone do not recover the ORA background or full GSEA ranking.",
         call. = FALSE)
  }
  if (file.exists(output)) stop("Choose a new output folder.", call. = FALSE)
  metadata <- list(contrast, organism, id_type, annotation)
  if (!all(vapply(metadata, function(value) {
    is.character(value) && length(value) == 1L && !is.na(value) && nzchar(trimws(value))
  }, logical(1L)))) {
    stop("Supply one nonempty contrast, organism, ID type and annotation label.", call. = FALSE)
  }
  format <- match.arg(format, c("deseq2", "limma"))
  columns <- switch(format,
    deseq2 = c(effect = "log2FoldChange", adjusted = "padj", score = "stat"),
    limma = c(effect = "logFC", adjusted = "adj.P.Val", score = "t"))

  raw <- utils::read.csv(csv, row.names = NULL, check.names = FALSE,
                        colClasses = "character", fileEncoding = "UTF-8-BOM")
  if (!nrow(raw) || anyDuplicated(names(raw))) {
    stop("The DE file needs data and distinct column headers.", call. = FALSE)
  }
  missing_columns <- setdiff(columns, names(raw))
  if (length(missing_columns)) {
    stop("Missing DE columns: ", paste(missing_columns, collapse = ", "),
         ". For GSEA, export the signed statistic from one comparison, such as a DESeq2 Wald stat or a limma moderated t.",
         call. = FALSE)
  }
  valid_name <- is.character(id_col) && length(id_col) == 1L && id_col %in% names(raw)
  valid_index <- is.numeric(id_col) && length(id_col) == 1L && id_col %in% seq_len(ncol(raw))
  if (!valid_name && !valid_index) stop("Set id_col to the gene identifier column.", call. = FALSE)
  ids <- raw[[id_col]]
  numeric_column <- function(name) {
    original <- trimws(raw[[name]])
    values <- suppressWarnings(as.numeric(original))
    bad <- which(is.na(values) & !is.na(original) & !original %in% c("", "NA", "NaN"))
    if (length(bad)) {
      stop("Column ", name, " must be numeric. First invalid data row: ", bad[1L], ".", call. = FALSE)
    }
    values
  }
  de <- data.frame(gene_id = trimws(ids), group = contrast,
                   log2fc = numeric_column(columns[["effect"]]),
                   p_adjust = numeric_column(columns[["adjusted"]]),
                   stat = numeric_column(columns[["score"]]))
  directional <- with(de, is.finite(stat) & is.finite(log2fc) & stat != 0 & log2fc != 0)
  if (any(sign(de$stat[directional]) != sign(de$log2fc[directional]))) {
    stop("Ranking scores and fold changes disagree in sign. Export the signed statistic and effect from the same contrast.",
         call. = FALSE)
  }

  geneset <- utils::read.delim(sets, check.names = FALSE, colClasses = "character",
                              fileEncoding = "UTF-8-BOM")
  if (!identical(names(geneset), c("term_id", "gene_id")) || !nrow(geneset)) {
    stop("Use a tab-separated gene-set table with the headers term_id and gene_id.", call. = FALSE)
  }
  ora_inputs <- genekitr::prepareORA(de, direction = direction, p_cutoff = p_cutoff,
                                     effect_cutoff = effect_cutoff)
  gsea_inputs <- genekitr::prepareGSEA(de, ranked_scope = scope)
  overview <- data.frame(input_rows = nrow(de), ora_background = ora_inputs$summary$universe_size,
                         selected_genes = ora_inputs$summary$foreground_size,
                         gsea_ranked = gsea_inputs$summary$ranked_genes)
  print(overview, row.names = FALSE)
  if (overview$ora_background > 0 && overview$selected_genes == overview$ora_background) {
    stop("Every eligible gene passed the foreground filter. Check that the CSV contains the complete DE results and that the foreground cutoff selects a subset.",
         call. = FALSE)
  }

  ora <- genekitr::compareORA(ora_inputs$gene_lists, ora_inputs$universe, geneset,
                             ora_background = "supplied", min_gset_size = min_size,
                             max_gset_size = max_size)
  gsea <- genekitr::compareGSEA(gsea_inputs, geneset, min_gset_size = min_size,
                               max_gset_size = max_size, seed = 1L)
  overview$ora_terms_tested <- sum(ora$results$status == "tested")
  overview$gsea_terms_tested <- sum(gsea$results$status == "tested")
  print(overview, row.names = FALSE)

  if (!dir.exists(dirname(output))) dir.create(dirname(output), recursive = TRUE)
  stage <- tempfile(".de-enrichment-", tmpdir = dirname(output))
  if (!dir.create(stage)) stop("Cannot create the output folder.", call. = FALSE)
  on.exit(unlink(stage, recursive = TRUE), add = TRUE)
  provenance <- list(input = basename(csv), species = organism, id_type = id_type,
                     annotation = annotation, collection = basename(sets), scope = scope,
                     contrast = contrast, direction = direction,
                     gene_adjusted_p_cutoff = p_cutoff, gene_effect_cutoff = effect_cutoff,
                     id_column = id_col, effect_column = columns[["effect"]],
                     adjusted_p_column = columns[["adjusted"]], rank_column = columns[["score"]])
  genekitr::exportEnrich(ora, file.path(stage, "ora"), provenance = provenance)
  genekitr::exportEnrich(gsea, file.path(stage, "gsea"), provenance = provenance)
  genekitr::exportXlsx(list(inputs = overview, settings = as.data.frame(provenance),
                            ora_selection = ora_inputs$audit, gsea_ranking = gsea_inputs$audit,
                            ora_terms = ora$results, gsea_terms = gsea$results,
                            ora_hits = ora$contributors, gsea_leading_edge = gsea$leading_edge),
                       filename = file.path(stage, "enrichment.xlsx"))

  terms <- subset(ora$results, status == "tested" & overlap > 0)
  if (nrow(terms)) {
    terms <- utils::head(terms[order(terms$p_adjust, terms$term_id), ], 12L)
    tracked <- data.frame(Description = terms$term_id, Count = terms$overlap,
                          FoldEnrich = (terms$overlap / terms$foreground_size) /
                            (terms$term_size / terms$background_size),
                          p.adjust = terms$p_adjust)
    ggplot2::ggsave(file.path(stage, "ora.pdf"),
                    genekitr::plotEnrich(tracked, plot_type = "dot"),
                    width = 8, height = 5)
  }
  tested <- subset(gsea$results, status == "tested" & is.finite(NES))
  if (nrow(tested)) {
    visible <- utils::head(tested$term_id[order(tested$p_adjust, tested$term_id)], 12L)
    ggplot2::ggsave(file.path(stage, "gsea.pdf"), genekitr::plotGSEACompare(gsea, terms = visible),
                   width = 8, height = 5)
  }
  if (file.exists(output) || !file.rename(stage, output)) {
    stop("Cannot finish writing the new output folder.", call. = FALSE)
  }
  message("Saved Excel and replay folders to ", normalizePath(output))
  invisible(output)
}
