#' Prioritize candidate target genes for regulatory elements
#'
#' @param id A table from \code{genRegion()}, or the same inputs accepted by
#'   that function, except for rsIDs which first require assembly-matched
#'   coordinates. Genomic intervals select overlapping candidate regulatory
#'   elements. Gene inputs select elements across the gene body and its flanks.
#' @param cell Cell context for a new query. Use \code{"OPC"} for human fetal
#'   oligodendrocyte precursor cell contacts. The default uses the context of
#'   a supplied region table, or retrieves annotations without a contact track.
#' @param flank Bases to search on each side of a new query. For coordinate
#'   inputs, flanks expand the promoter search without adding focal elements.
#' @param bed Use zero-based, half-open coordinates for a new peak table.
#' @param assembly Reference assembly for a new query. Use \code{"GRCh38"}
#'   (default) or \code{"GRCm39"} for mouse forebrain ATAC peaks. A supplied
#'   region table carries its assembly.
#' @param compare_tss Compare the RefSeq ranking with GENCODE v49 basic for
#'   GRCh38 queries with a contact track. Set to \code{FALSE} to use RefSeq only.
#' @param elements Use annotated elements or the exact input intervals.
#' @param tested Optional data frame with \code{element}, \code{gene} and
#'   logical \code{hit}, with \code{NA} for unresolved results. Include
#'   \code{query} for window-specific outcomes. These labels do not affect ranks.
#' @param gencode_input Saved GENCODE tracks from \code{attr(x, "gencode_input")}.
#'   Supply them with the saved \code{genRegion()} table to repeat the TSS
#'   comparison offline.
#' @return A data frame with one row per query, element and candidate gene.
#'   Printing previews the first-priority candidates per element. Use
#'   \code{summary(x)} for the complete per-element table and \code{as.data.frame(x)}
#'   for the candidate rows. The summary shows first candidates in native
#'   annotation labels, aligned GENCODE labels, and whether contact or
#'   distance determined first priority under each annotation. \code{basis_changed}
#'   is missing when the alternate ranking is unavailable.
#'   \code{distance_bp} is the distance from the element midpoint to the
#'   closest annotated TSS of that gene inside the window.
#'   \code{nearest} marks the nearest candidate within the window.
#'   \code{contact} reports a recorded bin-level contact, a queried track
#'   without a record, or an unavailable track. Candidates with recorded
#'   contacts share first priority. Other candidates are ordered by distance
#'   with ties retained. \code{shared_contact} marks candidates assigned
#'   to the same element and the same two reported bins. It is \code{NA}
#'   when a contact track is unavailable. The \code{evidence} attribute gives the intersecting
#'   coordinates, TSSs and contact sources. The \code{provenance} attribute
#'   gives the source and assembly.
#'   When a comparison is available, \code{priority_gencode} gives the
#'   alternate rank for matched candidates and \code{tss_sensitive} marks
#'   elements whose first-priority set changes. See \code{attr(x, "gencode")}
#'   for the complete alternate ranking, contact evidence and model matches.
#'   Save \code{attr(x, "gencode_input")} and the input region table with
#'   \code{saveRDS()} to repeat the comparison from the same transcript records.
#'   \code{selection} distinguishes unique and tied first ranks.
#'   \code{annotation_status} reports whether a candidate has a comparable
#'   alternate rank. With \code{tested}, \code{test_status} shows the supplied
#'   outcome or identifies candidates missing from that table.
#' @details Human elements come from ENCODE4. When using a mouse forebrain
#'   table, candidates are based on the returned ATAC peaks and nearest TSS.
#'   No native mouse contact track is currently available. A recorded contact
#'   links two bins, so neighboring elements can share a contact and elements
#'   crossing a bin boundary can have multiple candidates. Missing browser
#'   records give no inference about absence of a physical or functional link.
#'   Annotation models are aligned by gene name at overlapping same-strand
#'   loci, then by a shared splice junction with a unique reciprocal match.
#'   The latter compares transcript models without asserting gene identity
#'   across databases. Older region tables can be refreshed with \code{genRegion()}.
#' @seealso \code{\link{genRegion}()}, \code{\link{plotLink}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#genlink}{Online function guide}
#' @examples
#' \donttest{
#' locus <- genRegion("chr10:112945000-113031000", flank = 0, cell = "OPC")
#' links <- genLink(locus)
#' summary(links)
#' subset(links, element == "EH38E2925636")
#' }
#' @export
genLink <- function(id, cell = NULL, flank = 100000L, bed = FALSE, assembly = NULL, compare_tss = TRUE,
                    elements = c("annotated", "input"), tested = NULL, gencode_input = NULL) {
  elements <- match.arg(elements)
  tested <- linkTestInput(tested)
  if (!is.logical(compare_tss) || length(compare_tss) != 1L || is.na(compare_tss)) {
    stop("Choose TRUE or FALSE for 'compare_tss'.", call. = FALSE)
  }
  provenance <- attr(id, "provenance")
  if (!is.null(gencode_input) && (!compare_tss || !identical(provenance$assembly, "GRCh38") ||
      !(identical(provenance$cell, "OPC") || !is.null(provenance$contact_info)))) {
    stop("Use 'gencode_input' with compare_tss = TRUE and a saved GRCh38 genRegion() table with contacts.",
         call. = FALSE)
  }
  if (!is.null(assembly)) assembly <- match.arg(assembly, c("GRCh38", "GRCm39"))
  if (is.null(provenance$assembly)) {
    if (is.null(assembly)) assembly <- "GRCh38"
    org <- if (assembly == "GRCh38") "human" else "mouse"
    if (is.character(id) && any(grepl("^rs[0-9]+$", trimws(id), ignore.case = TRUE))) {
      stop("Resolve rsIDs to assembly-matched coordinates with annotateSnp() first.", call. = FALSE)
    }
    region <- if (org == "mouse" && is.null(cell)) "forebrain"
    id <- genRegion(id, org = org, cell = cell, flank = flank, bed = bed, region = region)
    provenance <- attr(id, "provenance")
  } else {
    if (!is.null(assembly) && !identical(assembly, provenance$assembly)) {
      stop("'assembly' must match the genRegion() table.", call. = FALSE)
    }
    if (!is.null(cell) || !missing(flank) || !missing(bed)) {
      stop("Set 'cell', 'flank' and 'bed' in genRegion() when supplying a region table.", call. = FALSE)
    }
  }

  windows <- attr(id, "regions")
  cols <- c("query", "type", "id", "chr", "start", "end", "gene", "source",
            "target_start", "target_end")
  if (!is.data.frame(id) || !all(cols %in% names(id)) || !is.data.frame(windows) ||
      !nrow(windows) || !all(c("query", "chr", "left", "right", "start", "end") %in% names(windows))) {
    stop("Supply a table returned by genRegion(), or a gene or interval query.", call. = FALSE)
  }
  candidates <- lapply(seq_len(nrow(windows)), function(i) {
    win <- windows[i, , drop = FALSE]
    rows <- id[id$query == win$query & id$chr == win$chr, , drop = FALSE]
    linkCandidates(rows, win, provenance, elements)
  })
  out <- do.call(rbind, lapply(candidates, "[[", "links"))
  evidence <- dplyr::bind_rows(lapply(candidates, "[[", "evidence"))
  rownames(out) <- NULL
  attr(out, "evidence") <- evidence
  attr(out, "provenance") <- provenance
  if (!nrow(out)) message("No overlapping elements with candidate TSSs. Check the query and search window.")
  if (nrow(out) && compare_tss && identical(provenance$assembly, "GRCh38") &&
      (identical(provenance$cell, "OPC") || !is.null(provenance$contact_info))) {
    out <- linkCompareTss(out, id, windows, provenance, elements, gencode_input)
  }
  if (!"annotation_status" %in% names(out)) {
    out$annotation_status <- rep(if (compare_tss) "Unavailable" else "Skipped", nrow(out))
  }
  out <- linkTestStatus(out, tested)
  class(out) <- c("genekitr_link", class(out))
  out
}

linkCandidates <- function(rows, win, provenance, elements = "annotated") {
  is_gene <- !grepl(":", win$query, fixed = TRUE)
  focus_start <- if (is_gene) win$left else win$start
  focus_end <- if (is_gene) win$right else win$end
  types <- if (elements == "input") "Query" else c("cCRE", "ATAC peak")
  elements <- rows[rows$type %in% types &
                     rows$start <= focus_end & rows$end >= focus_start, , drop = FALSE]
  elements <- unique(elements[c("id", "chr", "start", "end", "source")])
  names(elements)[1L] <- "element"
  elements <- dplyr::summarise(elements, source = paste(sort(unique(.data$source)), collapse = " | "),
                               .by = c("element", "chr", "start", "end"))
  promoters <- rows[rows$type == "Promoter" & !is.na(rows$gene) &
                      rows$target_start >= win$left & rows$target_start <= win$right,
                    c("gene", "target_start"), drop = FALSE]
  names(promoters)[2L] <- "tss"
  promoters <- unique(promoters)
  contacts <- rows[rows$type %in% c("OPC contact", "Contact") & !is.na(rows$gene), , drop = FALSE]
  has_track <- (identical(provenance$cell, "OPC") && !is.null(provenance$study)) ||
    !is.null(provenance$contact_info)
  by_tss <- dplyr::cross_join(elements, promoters)
  by_tss$distance_bp <- abs((by_tss$start + by_tss$end) / 2 - by_tss$tss)
  by_tss <- by_tss[order(by_tss$distance_bp, by_tss$tss), , drop = FALSE]
  pair_cols <- c("element", "chr", "start", "end", "gene")
  links <- by_tss[!duplicated(by_tss[pair_cols]), , drop = FALSE]
  links$query <- rep(win$query, nrow(links))
  contacts <- contacts[c("gene", "start", "end", "target_start", "target_end", "source")]
  names(contacts)[-1L] <- c("contact_start", "contact_end", "promoter_start", "promoter_end", "contact_source")
  evidence <- merge(by_tss[c(pair_cols, "tss")], contacts, by = "gene")
  evidence <- evidence[which(evidence$start <= evidence$contact_end &
    evidence$end >= evidence$contact_start & evidence$tss >= evidence$promoter_start &
    evidence$tss <= evidence$promoter_end), , drop = FALSE]
  evidence$query <- rep(win$query, nrow(evidence))
  evidence$overlap_bp <- pmin(evidence$end, evidence$contact_end) -
    pmax(evidence$start, evidence$contact_start) + 1
  evidence <- unique(evidence[c("query", pair_cols, "tss", "contact_start", "contact_end",
                                "promoter_start", "promoter_end", "overlap_bp", "contact_source")])
  evidence <- dplyr::mutate(evidence, shared_contact = dplyr::n_distinct(.data$gene) > 1L,
    .by = c("query", "element", "chr", "start", "end", "contact_start", "contact_end",
            "promoter_start", "promoter_end", "contact_source"))
  recorded <- unique(evidence[pair_cols])
  recorded$recorded <- rep(TRUE, nrow(recorded))
  links <- dplyr::left_join(links, recorded, by = pair_cols)
  observed <- !is.na(links$recorded)
  links$contact <- rep(if (has_track) "No record" else "Unavailable", nrow(links))
  links$contact[observed] <- "Recorded"
  shared <- unique(evidence[evidence$shared_contact, pair_cols, drop = FALSE])
  shared$shared_contact <- rep(TRUE, nrow(shared))
  links <- dplyr::left_join(links, shared, by = pair_cols)
  if (has_track) links$shared_contact[is.na(links$shared_contact)] <- FALSE
  links$nearest <- logical(nrow(links))
  links$priority <- integer(nrow(links))
  links$selection <- rep("Other", nrow(links))
  for (idx in split(seq_len(nrow(links)), links[c("element", "chr", "start", "end")], drop = TRUE)) {
    distance <- links$distance_bp[idx]
    links$nearest[idx] <- distance == min(distance)
    links$priority[idx] <- linkPriority(distance, observed[idx])
    first <- idx[links$priority[idx] == 1L]
    links$selection[first] <- if (length(first) == 1L) "Unique first" else "Tied first"
  }
  links <- links[order(links$chr, links$start, links$end, links$priority, links$gene),
    c("query", "element", "chr", "start", "end", "gene", "tss", "distance_bp",
      "nearest", "contact", "priority", "source", "shared_contact", "selection"), drop = FALSE]
  list(links = links, evidence = evidence)
}

linkTestInput <- function(tested) {
  if (is.null(tested)) return(NULL)
  keys <- c("element", "gene")
  if ("query" %in% names(tested)) keys <- c("query", keys)
  if (!is.data.frame(tested) || !all(c(keys, "hit") %in% names(tested)) ||
      !is.logical(tested$hit) || !is.null(dim(tested$hit)) || !all(vapply(tested[keys], function(x) {
        is.character(x) && is.null(dim(x)) && all(!is.na(x) & nzchar(trimws(x)))
      }, logical(1L)))) {
    stop("Supply a tested data frame with character element and gene and logical hit.", call. = FALSE)
  }
  tested <- unique(tested[c(keys, "hit")])
  if (anyDuplicated(tested[keys])) stop("Conflicting outcomes for the same tested candidate.", call. = FALSE)
  tested$test_status <- rep("Unresolved", nrow(tested))
  tested$test_status[which(tested$hit)] <- "Hit"
  tested$test_status[which(!tested$hit)] <- "Non-hit"
  tested[c(keys, "test_status")]
}

linkTestStatus <- function(out, tested) {
  if (is.null(tested)) return(out)
  add <- function(rows) {
    rows <- dplyr::left_join(rows, tested, by = setdiff(names(tested), "test_status"))
    rows$test_status[is.na(rows$test_status)] <- "Not in table"
    rows
  }
  out <- add(out)
  alternate <- attr(out, "gencode")
  if (!is.null(alternate)) attr(out, "gencode") <- add(alternate)
  out
}

linkPriority <- function(distance, observed) {
  # Contact tracks localize bins. Keep genes with a reported contact tied.
  score <- ifelse(observed %in% TRUE, -Inf, distance)
  match(score, sort(unique(score)))
}
