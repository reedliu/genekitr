enrichment_exact_ids <- function(geneset) {
  annotation <- attr(geneset, "annotation", exact = TRUE)
  id_type <- toupper(annotation$id_type)
  identical(geneset$type, "custom") ||
    (length(id_type) == 1L && !is.na(id_type) &&
       !id_type %in% c("SYMBOL", "NCBI GENE", "ENTREZID", "ENTREZ"))
}

report_enrichment_coverage <- function(input, used, mapping, geneset, method,
                                       min_gset_size, max_gset_size, universe = NULL) {
  qc <- checkEnrichInput(used, method = method, universe = universe, geneset = geneset,
                         min_gset_size = min_gset_size, max_gset_size = max_gset_size)
  counts <- qc$summary
  input_ids <- unique(input[!is.na(input) & nzchar(trimws(input))])
  mapping_message <- if (is.data.frame(mapping) && "input_id" %in% names(mapping)) {
    matched <- length(intersect(input_ids, mapping$input_id))
    paste0(" | IDs mapped ", matched, "/", length(input_ids))
  } else {
    ""
  }
  tested <- if (method == "ORA") {
    size <- if (!is.null(universe) && isTRUE(getOption("enrichment_force_universe"))) {
      counts$n_background_unique
    } else {
      counts$n_effective_background
    }
    paste0(" | background ", size)
  } else {
    ""
  }
  message(method, " | gene-set overlap ", counts$n_usable_annotated, "/", counts$n_unique_usable_ids,
          tested, mapping_message)
}
