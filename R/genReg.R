#' Query regulatory evidence and perturbation responses
#'
#' Look up candidate regulators of a gene or genes that respond
#' when the selected gene is perturbed.
#'
#' @param id Gene symbols. Supply one symbol or a character vector.
#' @param cell Optional cell-line or biosample names from the selected source. Matching ignores
#'   case and spaces.
#' @param output Use \code{"simple"} for one row per gene and regulator,
#'   or \code{"full"} for one row per matching perturbation experiment.
#' @param padj Adjusted P value cutoff for the differential expression results. Defaults to
#'   0.05 and includes values strictly below the cutoff.
#' @param direction Use \code{"upstream"} (default) to query candidate regulators
#'   of \code{id}, \code{"downstream"} to query expression responses after
#'   perturbing \code{id}, or \code{"both"} to return both views.
#' @param source Reference data source, \code{"gpsadb"} (default) or \code{"knocktf"}.
#' @param species Organism, \code{"human"} (default) or \code{"mouse"}. Mouse queries use KnockTF.
#'
#' @return A data frame. \code{"simple"} summarizes each gene and regulator pair.
#'   \code{top_log2fc} is the observed effect at \code{min_padj}, the lowest
#'   adjusted P value among contrasts passing the cutoff. \code{tested} and
#'   \code{changed} count tested and significant contrasts. \code{"full"}
#'   gives individual effects, adjusted P values and study metadata.
#'   Both tables prioritize pairs with a significant response and a literature
#'   reference within each query, then order by adjusted P value.
#'   Matched mouse rows expose TRRUST direction, PMID and reviewed model in
#'   the main table. \code{shared_pmid} lists citations shared with the
#'   perturbation study when present. The full table keeps original study
#'   IDs, constant experiment fields and citation details in \code{metadata}.
#'   Varying cell and method labels stay visible in the full table. Use
#'   \code{tidyr::unnest_wider(x, metadata)} to expand the study metadata.
#'   Combined queries label each row with its \code{query} and \code{direction}.
#' @details By default, queries use the Genekitr online reference, which combines
#'   CollecTRI with differential expression recalculated from GPSAdb counts using edgeR.
#'   Set the R option \code{genekitr.reg_reference} to a local reference file for offline
#'   queries, or \code{genekitr.reg_endpoint} to use a different query service.
#'   The \code{provenance} attribute records coverage and the model used.
#'   KnockTF results record \code{"knockTF"} as the source in \code{metadata}.
#'   Mouse candidates come from measured KnockTF responses, with literature
#'   annotations from TRRUST v2 where available. Unavailable study metadata
#'   appear as \code{NA}.
#'
#'   \code{supporting} and \code{opposing} compare the expression response
#'   after knockdown, knockout or CRISPRi with the curated direction. Lower
#'   expression agrees with activation and higher expression agrees with repression.
#'   The citation context describes the underlying model. A shared PMID
#'   identifies evidence from the same study.
#'   \code{no_reference} marks responses without a curated relationship and
#'   \code{not_comparable} marks curated responses without a comparable direction.
#'   The simple table counts both as \code{other}.
#'   If \code{tested} is zero, the response counts are \code{NA}.
#'   A zero response count with \code{tested} above zero means that no
#'   response passed the cutoff for that category. Different contrasts
#'   can share samples or a study. Downstream results describe other genes
#'   measured after perturbation, including genes without a CollecTRI
#'   relationship. Such rows have
#'   \code{NA} for \code{collectri}. They may reflect indirect responses.
#'   Downstream queries require a release built with transcriptome-wide results.
#' @seealso \code{\link{genExpr}()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#genreg}{Online function guide}
#' @export
#' @examples
#' \donttest{
#' head(genReg("CDKN1A"))
#' x <- genReg("CDKN1A", cell = "iPSCs", output = "full")
#' subset(x, dataset == "D26005")
#' head(genReg("CDKN1A", direction = "downstream"))
#' head(genReg("CDKN1A", direction = "both"))
#' x <- genReg("Yy1", species = "mouse", cell = "Skeletal muscle",
#'             direction = "downstream")
#' head(subset(x, !is.na(literature_pmid)))
#' }
genReg <- function(id, cell = NULL, output = c("simple", "full"), padj = 0.05,
                   direction = c("upstream", "downstream", "both"),
                   source = c("gpsadb", "knocktf"), species = c("human", "mouse")) {
  species <- match.arg(species)
  source <- if (missing(source) && species == "mouse") "knocktf" else match.arg(source)
  if (species == "mouse" && source != "knocktf") {
    stop("Use the KnockTF source for mouse queries.", call. = FALSE)
  }
  output <- match.arg(output)
  direction <- match.arg(direction)
  if (!is.character(id) || !is.null(dim(id)) || !length(id) || anyNA(id)) {
    stop("Supply one or more gene symbols.", call. = FALSE)
  }
  genes <- unique(toupper(trimws(id)))
  if (any(!grepl("^[A-Z0-9][A-Z0-9._-]{0,59}$", genes) | !grepl("[A-Z]", genes)) ||
      any(grepl("^ENS[A-Z]*G[0-9]+([.][0-9]+)?$", genes))) {
    example <- if (species == "mouse") "Cdkn1a" else "CDKN1A"
    stop("Use ", species, " gene symbols such as '", example, "'.", call. = FALSE)
  }
  if (!is.null(cell) && (!is.character(cell) || !is.null(dim(cell)) ||
      anyNA(cell) || any(!nzchar(trimws(cell))))) {
    stop("Supply cell-line or biosample names such as 'HCT 116'.", call. = FALSE)
  }
  if (!is.numeric(padj) || is.complex(padj) || length(padj) != 1L ||
      !is.finite(padj) || padj <= 0 || padj > 1) {
    stop("'padj' must be a number greater than 0 and at most 1.", call. = FALSE)
  }

  reference <- if (!is.null(getOption("genekitr.reg_reference"))) {
    regReference()
  } else {
    endpoint <- getOption("genekitr.reg_endpoint",
                          "https://genekitgulation-lhqgnjsyas.cn-shenzhen.fcapp.run")
    regOnlineReference(endpoint, genes, cell, direction, source, species)
  }
  if (source == "knocktf" && !identical(reference$provenance$resource, "KnockTF")) {
    stop("Select a KnockTF reference for a KnockTF query.", call. = FALSE)
  }
  reference_species <- reference$provenance$species
  if (is.null(reference_species)) reference_species <- "human"
  if (!identical(reference_species, species)) {
    stop("The reference does not match the selected species.", call. = FALSE)
  }
  if (species == "mouse" && length(cell) && identical(reference$provenance$metadata_experiments, 0L)) {
    stop("Biosample names are unavailable in this mouse KnockTF release. Omit 'cell'.", call. = FALSE)
  }
  if (direction != "upstream" && identical(reference$provenance$schema, 1L)) {
    stop("Use a Genekitr regulation release with downstream responses.", call. = FALSE)
  }
  if (isTRUE(reference$provenance$preview)) {
    message("Genekitr regulation preview. ", reference$provenance$modeled, " modeled GPSAdb datasets.")
  }

  studies <- reference$experiments[reference$experiments$status == "modeled", , drop = FALSE]
  if (length(cell)) {
    studies <- studies[regCellKey(studies$cell) %in% regCellKey(cell), , drop = FALSE]
  }
  directions <- if (direction == "both") c("upstream", "downstream") else direction
  tables <- lapply(directions, function(view) {
    table <- regDirection(reference, studies, genes, padj, output, view)
    if (direction == "both") {
      table$query <- if (view == "upstream") table$gene else table$regulator
      table$direction <- rep(view, nrow(table))
      table <- table[c("query", "direction", setdiff(names(table), c("query", "direction")))]
    }
    table
  })
  result <- dplyr::bind_rows(tables)
  rownames(result) <- NULL
  source_label <- if (identical(reference$provenance$resource, "KnockTF")) "knockTF" else "GPSAdb"
  if (output == "full") {
    metadata <- Map(list, source = rep(source_label, nrow(result)), pmid = result$pmid,
                    platform = result$platform, accession = result$accession)
    matches <- which(lengths(result$trrust) > 0L)
    for (i in matches) metadata[[i]]$trrust <- result$trrust[[i]]
    study_fields <- c("regulator_ensembl", "cell", "tissue", "method",
                      "n_samples", "n_control", "n_treated")
    for (field in study_fields) {
      values <- result[[field]]
      if (!is.null(values) && (field == "regulator_ensembl" || length(unique(values)) <= 1L)) {
        for (i in which(!is.na(values))) metadata[[i]][[field]] <- values[[i]]
        result[[field]] <- NULL
      }
    }
    result[intersect(c("pmid", "platform", "accession", "trrust"), names(result))] <- NULL
    result$metadata <- metadata
  }
  if (nrow(result)) {
    result <- result[!vapply(result, function(column) all(is.na(column)), logical(1L))]
  }
  attr(result, "provenance") <- c(reference$provenance,
                                 list(query_source = source_label, padj = padj,
                                      cell = cell, direction = direction))
  result
}

regCellKey <- function(label) gsub("[[:space:]]+", "", toupper(label))

regDirection <- function(reference, studies, genes, padj, output, direction) {
  upstream <- direction == "upstream"
  mouse <- identical(reference$provenance$species, "mouse")
  if (upstream) {
    candidates <- reference$edges[reference$edges$gene %in% genes, , drop = FALSE]
    missing <- setdiff(genes, candidates$gene)
    if (length(missing)) {
      message(if (mouse) "No tested regulators in this release for " else
        "No curated regulators in this release for ", toString(missing), ".")
    }
    effects <- reference$effects[reference$effects$gene %in% genes, , drop = FALSE]
  } else {
    studies <- studies[studies$regulator %in% genes, , drop = FALSE]
    missing <- setdiff(genes, studies$regulator)
    if (length(missing)) {
      message("No modeled perturbation in the selected cells for ", toString(missing), ".")
    }
    effects <- regDownstream(reference, studies$dataset)
  }
  tested <- dplyr::inner_join(effects, studies, by = "dataset", relationship = "many-to-one")
  if (upstream) {
    tested <- dplyr::inner_join(tested, candidates, by = c("gene", "regulator"),
                               relationship = "many-to-one")
  } else {
    tested <- tested[tested$gene != tested$regulator, , drop = FALSE]
    tested <- dplyr::left_join(tested, reference$edges, by = c("gene", "regulator"),
                              relationship = "many-to-one")
    candidates <- unique(tested[c("gene", "regulator", "collectri")])
  }
  full <- tested[!is.na(tested$padj) & tested$padj < padj, , drop = FALSE]
  curated <- full$collectri
  if (mouse && NROW(reference$trrust)) {
    full <- dplyr::left_join(full, reference$trrust, by = c("dataset", "regulator", "gene"),
                             relationship = "many-to-one")
    curated <- full$trrust_direction
  }
  loss <- full$perturbation %in% c("Knock_down", "Knock_out", "CRISPRi")
  expected <- unname(c(activation = -1L, repression = 1L)[curated])
  agrees <- sign(full$log2fc) == expected
  full$evidence <- dplyr::case_when(
    is.na(curated) ~ "no_reference",
    !loss | is.na(expected) | !is.finite(full$log2fc) | full$log2fc == 0 ~ "not_comparable",
    agrees ~ "supporting",
    TRUE ~ "opposing"
  )
  annotated <- which(lengths(full$trrust) > 0L)
  by_query <- if (upstream) match(full$gene, genes) else match(full$regulator, genes)

  if (output == "full") {
    if (length(annotated)) {
      literature <- dplyr::bind_rows(lapply(full$trrust[annotated], function(annotation) {
        regLiterature(list(annotation))
      }))
      literature <- literature[match(seq_len(nrow(full)), annotated), , drop = FALSE]
      full[names(literature)] <- literature
    }
    sort_by <- order(by_query, is.na(curated), full$padj, -abs(full$log2fc),
                     full$gene, full$regulator, full$dataset)
    fields <- c("gene", "regulator", "log2fc", "padj", "evidence", "collectri",
                  intersect(c("trrust_direction", "literature_pmid", "literature_context", "shared_pmid"), names(full)),
                  "regulator_ensembl",
                  "cell", "tissue", "method", "n_samples", "n_control", "n_treated",
                  "dataset", "pmid", "platform", "accession",
                  intersect("trrust", names(full)))
    for (column in setdiff(c("pmid", "platform", "accession"), names(full))) {
      full[[column]] <- rep(NA_character_, nrow(full))
    }
    if (identical(reference$provenance$resource, "KnockTF")) {
      fields <- setdiff(fields, "dataset")
    }
    result <- full[sort_by, fields, drop = FALSE]
    return(if (mouse) regMouseSymbols(result, tested, studies) else result)
  }

  denominator <- dplyr::summarise(tested, tested = sum(!is.na(.data$padj)),
                                  .by = c("gene", "regulator"))
  full <- full[order(full$padj, -abs(full$log2fc), full$dataset), , drop = FALSE]
  counts <- dplyr::summarise(full, supporting = sum(.data$evidence == "supporting"),
                             opposing = sum(.data$evidence == "opposing"),
                             other = sum(.data$evidence %in% c("no_reference", "not_comparable")),
                             top_log2fc = dplyr::first(.data$log2fc),
                             min_padj = dplyr::first(.data$padj),
                             .by = c("gene", "regulator"))
  result <- dplyr::left_join(candidates, denominator, by = c("gene", "regulator"))
  result <- dplyr::left_join(result, counts, by = c("gene", "regulator"))
  result$tested[is.na(result$tested)] <- 0L
  for (column in c("supporting", "opposing", "other")) {
    result[[column]][result$tested > 0L & is.na(result[[column]])] <- 0L
  }
  if (length(annotated)) {
    evidence <- full[lengths(full$trrust) > 0L, , drop = FALSE]
    literature <- dplyr::summarise(evidence, literature = list(regLiterature(.data$trrust)),
                                   .by = c("gene", "regulator"))
    literature <- dplyr::bind_cols(literature[c("gene", "regulator")],
                                   dplyr::bind_rows(literature$literature))
    result <- dplyr::left_join(result, literature, by = c("gene", "regulator"))
  }
  result$changed <- result$supporting + result$opposing + result$other
  if (!upstream) result <- result[which(result$changed > 0L), , drop = FALSE]
  curated_pair <- !is.na(result$collectri)
  if ("trrust_direction" %in% names(result)) curated_pair <- curated_pair | !is.na(result$trrust_direction)
  query <- if (upstream) result$gene else result$regulator
  result <- result[order(match(query, genes), is.na(result$min_padj), !curated_pair,
                         result$min_padj, -abs(result$top_log2fc), result$gene, result$regulator), , drop = FALSE]
  front <- c("gene", "regulator", "top_log2fc", "min_padj", "supporting", "opposing", "collectri",
             intersect(c("trrust_direction", "literature_pmid", "literature_context", "shared_pmid"), names(result)))
  result <- result[c(front, setdiff(names(result), front))]
  if (mouse) regMouseSymbols(result, tested, studies) else result
}

regLiterature <- function(annotations) {
  citations <- unique(do.call(c, lapply(annotations, "[[", "citations")))
  pmids <- vapply(citations, "[[", character(1L), "pmid")
  shared <- vapply(citations, function(citation) isTRUE(citation$same_study), logical(1L))
  collapse <- function(values) if (length(values)) paste(unique(values), collapse = " | ") else NA_character_
  contexts <- vapply(citations, function(citation) {
    if (is.null(citation$model)) return("Unreviewed")
    status <- gsub("_", " ", citation$context, fixed = TRUE)
    paste0(citation$model, " (", status, ")")
  }, character(1L))
  if (length(unique(contexts)) > 1L) contexts <- paste0(pmids, " ", contexts)
  list(trrust_direction = collapse(vapply(annotations, "[[", character(1L), "direction")),
       literature_pmid = collapse(pmids), literature_context = collapse(contexts),
       shared_pmid = collapse(pmids[shared]))
}

regMouseSymbols <- function(result, tested, studies) {
  gene_symbols <- tested$gene_symbol[match(result$gene, tested$gene)]
  regulator_symbols <- studies$regulator_symbol[match(result$regulator, studies$regulator)]
  result$gene <- dplyr::coalesce(gene_symbols, result$gene)
  result$regulator <- dplyr::coalesce(regulator_symbols, result$regulator)
  result
}

regDownstream <- function(reference, datasets) {
  if (is.data.frame(reference$downstream)) {
    return(reference$downstream[reference$downstream$dataset %in% datasets, , drop = FALSE])
  }
  empty <- reference$effects[FALSE, , drop = FALSE]
  if (!length(datasets)) return(empty)
  directory <- reference$provenance$downstream_dir
  dataset_pattern <- if (identical(reference$provenance$resource, "KnockTF")) {
    "^DataSet_[0-9]+_[0-9]+$"
  } else "^D[0-9]+$"
  if (!is.character(directory) || length(directory) != 1L || is.na(directory) ||
      !grepl("^downstream-[0-9a-f]{16}$", directory) ||
      any(!grepl(dataset_pattern, datasets))) {
    stop("Invalid downstream response reference.", call. = FALSE)
  }
  paths <- file.path(dirname(attr(reference, "path")), directory, paste0(datasets, ".rds"))
  if (!all(file.exists(paths))) {
    stop("The local release is missing one or more downstream response files.", call. = FALSE)
  }
  dplyr::bind_rows(c(list(empty), lapply(paths, readRDS)))
}

regReference <- local({
  loaded <- NULL

  function() {
    path <- getOption("genekitr.reg_reference",
                      system.file("extdata", "regulation", "reference.rds", package = "genekitr"))
    if (!is.character(path) || length(path) != 1L || is.na(path) || !file.exists(path)) {
      stop("Set 'genekitr.reg_reference' to the path of a Genekitr regulation reference.",
           call. = FALSE)
    }
    # Keep downstream files relative to the reference path, including symlinks.
    path <- file.path(normalizePath(dirname(path), mustWork = TRUE), basename(path))
    state <- file.info(path)[c("size", "mtime", "ctime")]
    if (identical(loaded$path, path) && identical(loaded$state, state)) {
      return(loaded$reference)
    }

    reference <- readRDS(path)
    if (!is.list(reference) || !isTRUE(reference$provenance$schema %in% c(1L, 2L)) ||
        !all(vapply(reference[c("edges", "experiments", "effects")], is.data.frame, logical(1L)))) {
      stop("Unsupported Genekitr regulation reference.", call. = FALSE)
    }
    attr(reference, "path") <- path
    loaded <<- list(path = path, state = state, reference = reference)
    reference
  }
})
