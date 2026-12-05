contextEvidenceRow <- function(assay, source, basis, context = NULL, n = NA_integer_,
                               total = NA_integer_, status = "Available") {
  label <- function(x) {
    x <- unique(x[!is.na(x) & nzchar(x)])
    if (length(x)) paste(x, collapse = " / ") else NA_character_
  }
  data.frame(assay = assay, source = label(source), context = label(context), basis = basis,
             n = n, total = total, status = status)
}

contextSampleInput <- function(x, org, type) {
  if (is.null(x)) return(NULL)
  provenance <- attr(x, "provenance")
  variants <- type == "variants"
  producer <- if (variants) "genMut(output = 'samples')" else "genProt() in a CPTAC study"
  fields <- c("gene", "sample", "patient", "sample_type", if (variants) "status" else "protein")
  profile <- if (variants) provenance$mutation_profile else provenance$protein_profile
  if (!is.data.frame(x) || !all(fields %in% names(x)) || !length(profile) ||
      !length(provenance$study) || anyNA(x[fields[1:4]]) ||
      anyDuplicated(x[c("gene", "sample")])) {
    stop("Supply a sample table from ", producer, " in '", type, "'.", call. = FALSE)
  }
  if (org != "human") stop("The sample table in '", type, "' is human.", call. = FALSE)
}

contextSamples <- function(x, gene, type) {
  if (is.null(x)) return(NULL)
  provenance <- attr(x, "provenance")
  variants <- type == "variants"
  if (variants) {
    columns <- unlist(lapply(c("expression_", "methylation_", "cna_"), function(prefix) {
      sort(names(x)[startsWith(names(x), prefix)])
    }), use.names = FALSE)
    gene_columns <- intersect(c(paste0("expression_", gene), paste0("cna_", gene)), columns)
    if (length(gene_columns)) {
      columns <- columns[columns %in% gene_columns | startsWith(columns, "methylation_")]
    }
    rows <- if (length(gene_columns)) x else x[x$gene == gene, , drop = FALSE]
  } else {
    columns <- intersect("rna", names(x))
    rows <- x[x$gene == gene, , drop = FALSE]
  }
  attr(rows, "provenance") <- provenance
  assay <- if (variants) "Variants" else "Protein"
  if (!nrow(rows)) {
    return(list(data = rows, evidence = contextEvidenceRow(assay, provenance$study, "Sample-level",
      n = 0L, total = 0L, status = "No sample rows")))
  }
  groups <- split(rows, list(rows$gene, rows$sample_type), drop = TRUE)
  evidence <- lapply(groups, contextSampleGroup, columns = columns, variants = variants,
                     source = provenance$study)
  list(data = rows, evidence = dplyr::bind_rows(evidence))
}

contextSampleGroup <- function(rows, columns, variants, source) {
  gene <- rows$gene[1L]
  sample_type <- rows$sample_type[1L]
  if (variants) {
    anchor <- rows$status %in% c("mutation_reported", "no_mutation_reported")
    assay <- paste("Variants", gene)
    labels <- sub("^expression_", "RNA ", columns)
    labels <- sub("^methylation_", "Methylation ", labels)
    labels <- sub("^cna_", "Copy number ", labels)
  } else {
    anchor <- is.finite(rows$protein)
    assay <- paste("Protein", gene)
    labels <- rep(paste("RNA", gene), length(columns))
  }
  measurements <- lapply(rows[columns], is.finite)
  matches <- c(list(anchor), lapply(measurements, function(measured) anchor & measured))
  names(matches) <- c(assay, if (length(labels)) paste(assay, "+", labels))
  if (length(columns) > 1L) {
    joint <- paste(c(assay, labels), collapse = " + ")
    matches[[joint]] <- Reduce(function(a, b) a & b, c(list(anchor), measurements))
  }
  dplyr::bind_rows(Map(function(label, measured) {
    n <- sum(measured)
    basis <- if (label == assay) "Sample-level" else "Same sample"
    status <- if (n > 0L) "Available" else if (label == assay) "No measurements" else "No complete pairs"
    contextEvidenceRow(label, source, basis, sample_type, n, nrow(rows), status)
  }, names(matches), matches))
}
