#' Query regulatory evidence and perturbation responses
#'
#' Look up candidate regulators of a gene or genes that respond
#' when the selected gene is perturbed.
#'
#' @param id Gene symbols. Supply one symbol or a character vector.
#' @param cell Optional cell-line or biosample names from the selected source.
#'   Unique partial names are accepted. Use \code{listBiosamples()} to find labels. Matching ignores
#'   case and spaces.
#' @param output Use \code{"simple"} for one row per gene and regulator,
#'   or \code{"full"} for one row per matching perturbation experiment.
#' @param padj Adjusted P value cutoff for the differential expression results. Defaults to
#'   0.05 and includes values strictly below the cutoff.
#' @param direction Use \code{"upstream"} to query candidate regulators
#'   of \code{id}, \code{"downstream"} to query expression responses after
#'   perturbing \code{id}, or \code{"both"} (default) to return both views.
#' @param source Use \code{"all"} (default), \code{"gpsadb"}, or \code{"knocktf"}.
#'   Human queries can combine both sources. A configured local reference
#'   supplies its own source.
#' @param species Organism, \code{"human"} (default) or \code{"mouse"}. Mouse queries use KnockTF.
#' @param org Species, an alias for \code{species}.
#' @param progress Show download progress. Defaults to interactive R sessions.
#'
#' @return A data frame. \code{"simple"} summarizes each gene and regulator pair.
#'   \code{response} counts up and down changes among significant contrasts.
#'   \code{significant} gives significant versus tested contrasts, e.g. 20/37.
#'   \code{literature} gives the curated direction. \code{direction_agreement}
#'   counts significant, comparable perturbation contrasts whose response
#'   agrees or disagrees with the direction expected from that annotation.
#'   This column was named \code{literature_fit} in earlier V2 previews.
#'   For EZH2 and TP53, \code{response} shows 8 up and 12 down. CollecTRI
#'   annotates repression, so weakening EZH2 is expected to increase TP53
#'   expression. The 8 up and 12 down contrasts therefore give 8 agree and
#'   12 disagree in \code{direction_agreement}. For an annotated activator,
#'   a decrease after weakening the regulator counts as agreement.
#'   \code{direction_agreement} is missing when no contrasts can be compared.
#'   \code{"full"} gives individual effects, adjusted P values and study metadata.
#'   \code{source} lists databases with significant responses in the simple
#'   table and identifies each database in the full table for combined queries.
#'   \code{overlap_candidate} in the full table flags potential matches between
#'   GPSAdb and KnockTF contrasts.
#'   Both tables prioritize pairs with a significant response and a literature
#'   reference within each query, then order by adjusted P value.
#'   Matched mouse rows show TRRUST PMIDs and reviewed models. In a dual
#'   query, the input symbol is in \code{gene} for upstream and
#'   \code{regulator} for downstream results. The full table also keeps
#'   \code{query}. Use \code{regEvidence()} to open a selected pair's studies.
#' @details Human queries combine GPSAdb differential expression recalculated
#'   with edgeR, published KnockTF results, and CollecTRI literature directions.
#'   The expanded online human upstream release also finds regulators whose
#'   perturbation significantly changed the queried gene in the selected experiments.
#'   These responses may be indirect. A blank literature field indicates that the
#'   pair has no CollecTRI annotation in this release.
#'   Response counts describe database contrasts. Candidate overlaps are kept
#'   for comparison because the original sample groups may differ.
#'   Set the R option \code{genekitr.reg_reference} to a local reference file for offline
#'   queries. Set it to \code{TRUE} to download and cache the fixed human
#'   GPSAdb preview (1.7 MB, five modeled experiments). Set
#'   \code{genekitr.reg_endpoint} to use a different online query service.
#'   Online queries retry temporary download failures. Run the same query
#'   again in the current R session to reuse downloaded data after an interruption.
#'   If one database is unavailable, successful results carry a
#'   \code{problems} attribute with a call to retry the affected source.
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
#'   Up and down counts refer to changes in the responding gene.
#'   Different contrasts
#'   can share samples or a study. Downstream results describe other genes
#'   measured after perturbation, including genes without a CollecTRI
#'   relationship. Such rows have
#'   \code{NA} for \code{collectri}. They may reflect indirect responses.
#'   Downstream queries require a release built with transcriptome-wide results.
#' @seealso \code{\link{plotReg}()}, \code{\link{regEvidence}()}, \code{\link{genExpr}()}, \code{\link{listBiosamples}()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/genreg.html}{Online function guide}
#' @export
#' @examples
#' \dontrun{
#' x <- genReg(c("CDKN1A", "TP53"))
#' head(subset(x, gene == "TP53" & direction == "upstream"))
#' regEvidence(x, gene = "TP53", regulator = "JUN")
#' x <- genReg("CDKN1A", cell = "iPSCs", direction = "upstream",
#'             source = "gpsadb", output = "full")
#' subset(x, dataset == "D26005")
#' head(genReg("CDKN1A", direction = "downstream"))
#' x <- genReg("Yy1", species = "mouse", cell = "Skeletal muscle",
#'             direction = "downstream")
#' head(subset(x, !is.na(literature_pmid)))
#' }
genReg <- function(id, cell = NULL, output = c("simple", "full"), padj = 0.05,
                   direction = c("both", "upstream", "downstream"),
                   source = c("all", "gpsadb", "knocktf"), species = c("human", "mouse"),
                   progress = interactive(), org = NULL) {
  species <- biosampleOrg(species, org, missing(species))
  source <- match.arg(source)
  if (species == "mouse" && source == "gpsadb") {
    stop("Use the KnockTF source for mouse queries.", call. = FALSE)
  }
  output <- match.arg(output)
  default_direction <- missing(direction)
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
  if (!is.logical(progress) || length(progress) != 1L || is.na(progress)) {
    stop("'progress' must be TRUE or FALSE.", call. = FALSE)
  }

  bar <- NULL
  reverse <- NULL
  problems <- list()
  if (!is.null(getOption("genekitr.reg_reference"))) {
    reference <- regReference()
    local_source <- if (identical(reference$provenance$resource, "KnockTF")) "knocktf" else "gpsadb"
    if (source != "all" && source != local_source) {
      stop("The local regulation reference uses source '", local_source, "'.", call. = FALSE)
    }
    if (default_direction && identical(reference$provenance$schema, 1L)) direction <- "upstream"
    sources <- local_source
  } else {
    sources <- if (species == "mouse") "knocktf" else
      if (source == "all") c("gpsadb", "knocktf") else source
    endpoint <- getOption("genekitr.reg_endpoint",
                          "https://genekitgulation-lhqgnjsyas.cn-shenzhen.fcapp.run")
    if (progress) {
      message("Loading regulation data")
      bar <- utils::txtProgressBar(max = length(sources) + 0.15, width = 35, style = 3L)
      on.exit(close(bar), add = TRUE)
    }
    shown <- 0
    retry_shown <- FALSE
    on_retry <- function() {
      if (!is.null(bar) && !retry_shown) {
        message("\nConnection interrupted. Retrying the affected requests.")
        retry_shown <<- TRUE
      }
    }
    references <- lapply(seq_along(sources), function(i) {
      database <- sources[[i]]
      update <- function(fraction) {
        value <- i - 1 + fraction
        if (!is.null(bar) && value > shown) {
          utils::setTxtProgressBar(bar, value)
          shown <<- value
        }
      }
      tryCatch({
        ref <- regOnlineReference(endpoint, genes, cell, direction, database, species,
                                  progress = update, on_retry = on_retry)
        if (database == "knocktf" && !identical(ref$provenance$resource, "KnockTF")) {
          stop("The online reference does not match source 'knocktf'.", call. = FALSE)
        }
        ref
      }, error = identity)
    })
    failed <- vapply(references, inherits, logical(1L), what = "error")
    if (all(failed)) stop(references[[1L]])
    for (i in which(failed)) {
      problems[[length(problems) + 1L]] <- data.frame(source = sources[i], step = "reference",
                                                     message = conditionMessage(references[[i]]))
    }
    references <- references[!failed]
    sources <- sources[!failed]
    reference <- if (length(sources) == 1L) references[[1L]] else regCombineReferences(references)
    if (species == "human" && direction != "downstream") {
      versions <- stats::setNames(lapply(references, function(ref) ref$provenance$version), sources)
      version_pattern <- "^[0-9]{4}[.][0-9]{2}[.][0-9]{2}-[0-9a-f]{12}$"
      if (all(vapply(versions, function(version) is.character(version) &&
                     length(version) == 1L && grepl(version_pattern, version), logical(1L)))) {
        reverse <- tryCatch({
          regReverseReference(endpoint, genes, versions, on_retry, function(fraction) {
            if (!is.null(bar)) utils::setTxtProgressBar(bar, length(sources) + 0.15 * fraction)
          })
        }, error = function(e) {
          problems[[length(problems) + 1L]] <<- data.frame(source = sources, step = "expanded upstream",
                                                           message = conditionMessage(e))
          NULL
        })
      }
    }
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

  source_labels <- unname(c(gpsadb = "GPSAdb", knocktf = "knockTF")[sources])
  selected_cells <- NULL
  if (length(cell)) {
    studies <- reference$experiments
    tested <- if (direction != "downstream" && is.null(reverse)) {
      reference$effects$dataset[reference$effects$gene %in% genes]
    }
    relevant <- studies$dataset %in% tested | (direction != "upstream" & studies$regulator %in% genes)
    available <- studies$cell[relevant & studies$status %in% "modeled"]
    if (!is.null(reverse)) {
      studies <- reverse$experiments
      tested <- reverse$effects$dataset[reverse$effects$gene %in% genes]
      available <- c(available, studies$cell[studies$dataset %in% tested &
        studies$status %in% "modeled" & studies$source %in% source_labels])
    }
    guide <- paste0("listBiosamples(source = 'reg', id = '", genes[1L], "', org = '", species, "')")
    selected_cells <- biosampleKey(stats::na.omit(biosampleMatch(cell, available, "regulation biosample",
                                                               guide, strict = FALSE)))
  }
  combined <- length(source_labels) > 1L
  directions <- if (direction == "both") c("upstream", "downstream") else direction
  tables <- lapply(directions, function(view) {
    expanded <- view == "upstream" && !is.null(reverse)
    selected <- reference
    if (expanded) {
      selected$experiments <- reverse$experiments[reverse$experiments$source %in% source_labels, , drop = FALSE]
      selected$effects <- reverse$effects
    }
    studies <- selected$experiments[selected$experiments$status == "modeled", , drop = FALSE]
    if (!combined) studies$source <- rep(source_labels, nrow(studies))
    if (length(cell)) {
      studies <- studies[biosampleKey(studies$cell) %in% selected_cells, , drop = FALSE]
    }
    table <- regDirection(selected, studies, genes, padj, output, view, combined, expanded)
    if (direction == "both") {
      table$query <- if (view == "upstream") table$gene else table$regulator
      table$direction <- rep(view, nrow(table))
      table <- table[c("query", "direction", setdiff(names(table), c("query", "direction")))]
    }
    table
  })
  result <- dplyr::bind_rows(tables)
  if (direction == "both") {
    result <- result[order(match(toupper(result$query), genes), match(result$direction, directions)), , drop = FALSE]
  }
  rownames(result) <- NULL
  if (output == "full") {
    row_source <- if (combined) result$source else rep(source_labels, nrow(result))
    metadata <- Map(list, source = row_source, pmid = result$pmid, platform = result$platform,
                    accession = result$accession, accession_url = result$accession_url)
    matches <- which(lengths(result$trrust) > 0L)
    for (i in matches) metadata[[i]]$trrust <- result$trrust[[i]]
    for (i in which(!is.na(result$study_group))) metadata[[i]]$study_group <- result$study_group[[i]]
    study_fields <- c("regulator_ensembl", "cell", "tissue", "method",
                      "n_samples", "n_control", "n_treated")
    for (field in study_fields) {
      values <- result[[field]]
      if (!is.null(values) && (field == "regulator_ensembl" || length(unique(values)) <= 1L)) {
        for (i in which(!is.na(values))) metadata[[i]][[field]] <- values[[i]]
        result[[field]] <- NULL
      }
    }
    result[intersect(c("pmid", "platform", "accession", "accession_url", "trrust", "study_group"), names(result))] <- NULL
    result$metadata <- metadata
  } else {
    result <- regSimple(result)
  }
  if (nrow(result)) {
    result <- result[!vapply(result, function(column) all(is.na(column)), logical(1L))]
  }
  attr(result, "provenance") <- c(reference$provenance,
                                 list(query_source = source_labels, padj = padj,
                                      cell = cell, direction = direction),
                                 if (!is.null(reverse)) list(reverse_version = reverse$version))
  if (length(problems)) {
    issues <- dplyr::bind_rows(problems)
    issues$call <- vapply(issues$source, function(database) {
      paste(deparse(as.call(c(list(as.name("genReg"), id = id, cell = cell,
        output = output, padj = padj, direction = direction, source = database,
        species = species, progress = progress)))), collapse = " ")
    }, character(1L))
    attr(result, "problems") <- issues
    message("Some regulation data were unavailable. See attr(result, 'problems') for retry calls.")
  }
  if (!is.null(bar)) utils::setTxtProgressBar(bar, length(sources) + 0.15)
  result
}

regSimple <- function(result) {
  changed <- dplyr::coalesce(result$changed, 0L)
  remaining <- changed - dplyr::coalesce(result$up, 0L) - dplyr::coalesce(result$down, 0L)
  result$response <- dplyr::case_when(
    result$tested == 0L ~ "Not tested",
    changed == 0L ~ "No significant response",
    remaining > 0L ~ paste(result$up, "up /", result$down, "down /", remaining, "unclassified"),
    TRUE ~ paste(result$up, "up /", result$down, "down")
  )
  result$significant <- sprintf("%d/%d", changed, result$tested)
  result$literature <- ifelse(is.na(result$collectri), NA_character_,
                              paste("CollecTRI", result$collectri, sep = " / "))
  if ("trrust_direction" %in% names(result)) {
    annotated <- !is.na(result$trrust_direction)
    result$literature[annotated] <- paste("TRRUST", result$trrust_direction[annotated], sep = " / ")
  }
  comparable <- which(dplyr::coalesce(result$supporting + result$opposing, 0L) > 0L)
  result$direction_agreement <- rep(NA_character_, nrow(result))
  result$direction_agreement[comparable] <- paste(
    result$supporting[comparable], "agree /", result$opposing[comparable], "disagree"
  )
  columns <- c("direction", "gene", "regulator", "response", "significant", "source",
               "literature", "direction_agreement", "literature_pmid", "literature_context")
  result[intersect(columns, names(result))]
}

regCombineReferences <- function(references) {
  gpsadb <- references[[1L]]
  knocktf <- references[[2L]]
  gpsadb$experiments$source <- rep("GPSAdb", nrow(gpsadb$experiments))
  knocktf$experiments$source <- rep("knockTF", nrow(knocktf$experiments))
  experiments <- dplyr::bind_rows(gpsadb$experiments, knocktf$experiments)
  if (anyDuplicated(experiments$dataset)) {
    stop("The combined regulation references have duplicate contrast IDs.", call. = FALSE)
  }
  edges <- unique(dplyr::bind_rows(gpsadb$edges, knocktf$edges))
  if (anyDuplicated(edges[c("gene", "regulator")])) {
    edges <- dplyr::summarise(edges, collectri = {
      signs <- unique(.data$collectri[!is.na(.data$collectri)])
      if (length(signs) > 1L) "mixed" else signs[1L]
    }, .by = c("gene", "regulator"))
  }
  list(provenance = list(species = "human", sources = list(GPSAdb = gpsadb$provenance,
                                                           knockTF = knocktf$provenance)),
       experiments = experiments, edges = edges,
       effects = dplyr::bind_rows(gpsadb$effects, knocktf$effects),
       downstream = dplyr::bind_rows(gpsadb$downstream, knocktf$downstream))
}

regDirection <- function(reference, studies, genes, padj, output, direction, combined,
                         expanded = FALSE) {
  upstream <- direction == "upstream"
  mouse <- identical(reference$provenance$species, "mouse")
  if (upstream) {
    candidates <- reference$edges[reference$edges$gene %in% genes, , drop = FALSE]
    effects <- reference$effects[reference$effects$gene %in% genes, , drop = FALSE]
  } else {
    studies <- studies[studies$regulator %in% genes, , drop = FALSE]
    missing <- setdiff(genes, studies$regulator)
    if (length(missing)) {
      message("No modeled perturbation in the selected cells for ", toString(missing), ".")
    }
    effects <- regDownstream(reference, studies$dataset)
  }
  if (output == "simple") {
    fields <- c("dataset", "regulator", "regulator_symbol", "perturbation", "source")
    studies <- studies[intersect(fields, names(studies))]
  }
  tested <- dplyr::inner_join(effects, studies, by = "dataset", relationship = "many-to-one")
  if (upstream) {
    if (expanded) {
      pairs <- unique(tested[which(tested$gene != tested$regulator & tested$padj < padj),
                             c("gene", "regulator")])
      added <- dplyr::anti_join(pairs, candidates, by = c("gene", "regulator"))
      candidates <- dplyr::bind_rows(candidates, added)
    }
    missing <- setdiff(genes, candidates$gene)
    if (length(missing)) {
      message(if (mouse || expanded) "No candidate regulators for " else
        "No curated regulators in this release for ", toString(missing), ".")
    }
    tested <- dplyr::inner_join(tested, candidates, by = c("gene", "regulator"),
                               relationship = "many-to-one")
  } else {
    tested <- tested[tested$gene != tested$regulator, , drop = FALSE]
  }
  full <- tested[!is.na(tested$padj) & tested$padj < padj, , drop = FALSE]
  if (!upstream) {
    full <- dplyr::left_join(full, reference$edges, by = c("gene", "regulator"),
                            relationship = "many-to-one")
  }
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
  if (combined && output == "full") {
    full$overlap_candidate <- regOverlapCandidates(full)
  }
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
                  "dataset", "pmid", "platform", "accession", "accession_url",
                  intersect(c("trrust", "study_group"), names(full)))
    for (column in setdiff(c("pmid", "platform", "accession", "accession_url"), names(full))) {
      full[[column]] <- rep(NA_character_, nrow(full))
    }
    if (combined) {
      fields <- append(fields, c("source", "overlap_candidate"), after = 2L)
      full$dataset[full$source == "knockTF"] <- NA_character_
    } else if (identical(reference$provenance$resource, "KnockTF")) {
      fields <- setdiff(fields, "dataset")
    }
    result <- full[sort_by, fields, drop = FALSE]
    return(if (mouse) regMouseSymbols(result, tested, studies) else result)
  }

  if (!upstream) candidates <- unique(full[c("gene", "regulator", "collectri")])
  # Count all tested contrasts for each candidate, including nonsignificant responses.
  gene_levels <- unique(tested$gene)
  regulator_levels <- unique(tested$regulator)
  pair_id <- function(data) {
    match(data$gene, gene_levels) +
      as.double(length(gene_levels)) * (match(data$regulator, regulator_levels) - 1L)
  }
  tested_group <- match(pair_id(tested)[!is.na(tested$padj)], pair_id(candidates))
  candidates$tested <- tabulate(tested_group, nbins = nrow(candidates))
  full <- full[order(full$padj, -abs(full$log2fc), full$dataset), , drop = FALSE]
  pair <- paste(full$gene, full$regulator)
  first <- !duplicated(pair)
  indicators <- cbind(supporting = as.integer(full$evidence == "supporting"),
                      opposing = as.integer(full$evidence == "opposing"),
                      up = as.integer(is.finite(full$log2fc) & full$log2fc > 0),
                      down = as.integer(is.finite(full$log2fc) & full$log2fc < 0),
                      changed = rep(1L, nrow(full)))
  if (combined) {
    indicators <- cbind(indicators, gpsadb = as.integer(full$source == "GPSAdb"),
                        knocktf = as.integer(full$source == "knockTF"))
  }
  totals <- if (length(pair)) rowsum(indicators, pair, reorder = FALSE) else indicators
  counts <- dplyr::bind_cols(full[first, c("gene", "regulator", "log2fc", "padj")],
                             as.data.frame(totals))
  if (combined) {
    counts$source <- dplyr::case_when(
      counts$gpsadb > 0L & counts$knocktf > 0L ~ "GPSAdb | knockTF",
      counts$gpsadb > 0L ~ "GPSAdb",
      TRUE ~ "knockTF"
    )
    counts[c("gpsadb", "knocktf")] <- NULL
  }
  result <- dplyr::left_join(candidates, counts, by = c("gene", "regulator"))
  if (length(annotated)) {
    evidence <- full[lengths(full$trrust) > 0L, , drop = FALSE]
    literature <- dplyr::summarise(evidence, literature = list(regLiterature(.data$trrust)),
                                   .by = c("gene", "regulator"))
    literature <- dplyr::bind_cols(literature[c("gene", "regulator")],
                                   dplyr::bind_rows(literature$literature))
    result <- dplyr::left_join(result, literature, by = c("gene", "regulator"))
  }
  if (!upstream) result <- result[which(result$changed > 0L), , drop = FALSE]
  curated_pair <- !is.na(result$collectri)
  if ("trrust_direction" %in% names(result)) curated_pair <- curated_pair | !is.na(result$trrust_direction)
  query <- if (upstream) result$gene else result$regulator
  result <- result[order(match(query, genes), is.na(result$padj), !curated_pair,
                         result$padj, -abs(result$log2fc), result$gene, result$regulator), , drop = FALSE]
  if (mouse) regMouseSymbols(result, tested, studies) else result
}

regOverlapCandidates <- function(responses) {
  marked <- rep(NA, nrow(responses))
  if (!"gpsadb_candidate" %in% names(responses)) return(marked)
  knocktf <- which(responses$source == "knockTF" & !is.na(responses$gpsadb_candidate))
  gpsadb <- which(responses$source == "GPSAdb")
  if (!length(knocktf) || !length(gpsadb)) return(marked)

  keys <- with(responses[gpsadb, ], paste(gene, regulator, dataset))
  candidates <- strsplit(responses$gpsadb_candidate[knocktf], ";", fixed = TRUE)
  candidate_rows <- rep(knocktf, lengths(candidates))
  candidate_keys <- paste(responses$gene[candidate_rows], responses$regulator[candidate_rows],
                          unlist(candidates, use.names = FALSE))
  matching <- match(candidate_keys, keys, nomatch = 0L)
  marked[c(candidate_rows[matching > 0L], gpsadb[matching])] <- TRUE
  marked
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
    path <- getOption("genekitr.reg_reference")
    if (isTRUE(path)) path <- releaseReference("regulation-preview.rds")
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
