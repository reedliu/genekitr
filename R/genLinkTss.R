linkCompareTss <- function(refseq, region, windows, provenance, elements, gencode_input) {
  inputs <- attr(region, "link_inputs")
  key <- paste(windows$chr, windows$left, windows$right)
  if (is.null(inputs) || !all(key %in% names(inputs))) {
    if (!is.null(gencode_input)) {
      stop("The saved region table lacks the RefSeq and contact inputs. Refresh it with genRegion().",
           call. = FALSE)
    }
    message("Run genRegion() again to compare TSS annotations for this region table.")
    return(refseq)
  }
  track <- "wgEncodeGencodeBasicV49"
  distinct <- !duplicated(key)
  requests <- data.frame(track = track, chr = windows$chr[distinct],
                         left = windows$left[distinct], right = windows$right[distinct])
  if (is.null(gencode_input)) {
    transcripts <- tryCatch(regionUcscBatch("hg38", requests), error = function(error) {
      message("GENCODE comparison unavailable. ", conditionMessage(error))
      NULL
    })
    if (is.null(transcripts)) return(refseq)
    transcripts <- stats::setNames(transcripts, key[distinct])
    attr(transcripts, "track") <- track
    attr(transcripts, "assembly") <- "GRCh38"
    attr(transcripts, "retrieved") <- format(Sys.time(), tz = "UTC", usetz = TRUE)
  } else {
    transcripts <- gencode_input
    fields <- c("name2", "strand", "txStart", "txEnd", "exonCount", "exonStarts", "exonEnds")
    valid <- function(data) is.data.frame(data) && (!nrow(data) || all(fields %in% names(data)))
    if (!is.list(transcripts) || !identical(attr(transcripts, "track"), track) ||
        !identical(attr(transcripts, "assembly"), "GRCh38") || anyDuplicated(names(transcripts)) ||
        !all(key %in% names(transcripts)) || !all(vapply(transcripts[unique(key)], valid, logical(1L)))) {
      stop("GENCODE input must contain GRCh38 GENCODE v49 basic tracks for the saved region windows.",
           call. = FALSE)
    }
  }
  models <- lapply(seq_len(nrow(windows)), function(i) {
    win <- windows[i, , drop = FALSE]
    data <- transcripts[[key[i]]]
    input <- inputs[[key[i]]]
    matches <- linkMatchGenes(input$refseq, data)
    gene <- match(data$name2, matches$gencode_gene)
    unaligned <- is.na(gene) & data$name2 %in% input$refseq$name2
    data$name2[unaligned] <- paste(data$name2[unaligned], "[GENCODE]")
    data$name2[!is.na(gene)] <- matches$refseq_gene[gene[!is.na(gene)]]
    promoters <- regionGenes(data, win$chr, win$left, win$right, win$right, "GENCODE v49 basic")
    imported <- provenance$contact_info
    contacts <- if (is.null(imported)) regionOpcContacts(input$anchors, promoters, win$chr) else
      regionOpcContacts(input$anchors, promoters, win$chr, type = "Contact", source = imported$source)
    rows <- region[region$query == win$query & region$chr == win$chr &
                     region$type %in% c("Query", "cCRE", "ATAC peak"), , drop = FALSE]
    result <- linkCandidates(dplyr::bind_rows(rows, promoters, contacts), win, provenance, elements)
    matches$query <- rep(win$query, nrow(matches))
    c(result, list(matches = matches))
  })
  gencode <- dplyr::bind_rows(lapply(models, "[[", "links"))
  gencode_evidence <- dplyr::bind_rows(lapply(models, "[[", "evidence"))
  matches <- dplyr::bind_rows(lapply(models, "[[", "matches"))
  element <- c("query", "element", "chr", "start", "end")
  pair <- c(element, "gene")
  # Keep candidates seen in just one model in the original or alternate table.
  # Use the native names for unmatched loci when comparing each first-priority set.
  ref_top <- refseq[refseq$priority == 1L, pair, drop = FALSE]
  gen_top <- gencode[gencode$priority == 1L, pair, drop = FALSE]
  changed <- unique(rbind(dplyr::anti_join(ref_top, gen_top, by = pair),
                          dplyr::anti_join(gen_top, ref_top, by = pair))[element])
  checked <- unique(gencode[element])
  flags <- dplyr::left_join(checked, dplyr::mutate(changed, tss_sensitive = TRUE), by = element)
  flags$tss_sensitive[is.na(flags$tss_sensitive)] <- FALSE
  gencode <- dplyr::left_join(gencode, flags, by = element)
  ranks <- gencode[c(pair, "priority")]
  names(ranks)[ncol(ranks)] <- "priority_gencode"
  out <- dplyr::left_join(dplyr::left_join(refseq, ranks, by = pair), flags, by = element)
  out$annotation_status <- ifelse(is.na(out$tss_sensitive), "Unavailable",
                                  ifelse(is.na(out$priority_gencode), "No alternate rank", "Compared"))
  attr(out, "evidence") <- attr(refseq, "evidence")
  attr(gencode, "evidence") <- gencode_evidence
  attr(gencode, "model_matches") <- matches
  provenance$alternate_tss <- "UCSC GENCODE v49 basic"
  provenance$alternate_tss_retrieved <- attr(transcripts, "retrieved")
  attr(gencode, "provenance") <- provenance
  attr(out, "provenance") <- provenance
  attr(out, "gencode") <- gencode
  attr(out, "gencode_input") <- transcripts
  n_changed <- sum(flags$tss_sensitive)
  if (n_changed) message("First-priority candidates differ between RefSeq and GENCODE for ",
                         n_changed, if (n_changed == 1L) " element." else " elements.")
  out
}

linkMatchGenes <- function(refseq, gencode) {
  empty <- data.frame(refseq_gene = character(), gencode_gene = character(), match = character())
  if (!nrow(refseq) || !nrow(gencode)) return(empty)
  fields <- c("txStart", "txEnd", "name2", "strand")
  common <- merge(unique(refseq[fields]), unique(gencode[fields]),
                  by = c("name2", "strand"), suffixes = c(".ref", ".gen"))
  symbols <- unique(common$name2[common$txStart.ref < common$txEnd.gen &
                                  common$txStart.gen < common$txEnd.ref])
  matched <- data.frame(refseq_gene = symbols, gencode_gene = symbols,
                        match = rep("Same name and overlapping locus", length(symbols)))
  ref_junctions <- linkSpliceJunctions(refseq)
  gen_junctions <- linkSpliceJunctions(gencode)
  shared <- unique(merge(ref_junctions, gen_junctions, by = "junction")[c("gene.x", "gene.y")])
  names(shared) <- c("refseq_gene", "gencode_gene")
  shared <- shared[!shared$refseq_gene %in% symbols & !shared$gencode_gene %in% symbols, , drop = FALSE]
  unique_ref <- !(duplicated(shared$refseq_gene) | duplicated(shared$refseq_gene, fromLast = TRUE))
  unique_gen <- !(duplicated(shared$gencode_gene) | duplicated(shared$gencode_gene, fromLast = TRUE))
  shared <- shared[unique_ref & unique_gen, , drop = FALSE]
  shared$match <- rep("Shared splice junction", nrow(shared))
  rbind(matched, shared)
}

linkSpliceJunctions <- function(data) {
  multi <- which(data$exonCount > 1L)
  start <- strsplit(data$exonStarts[multi], ",", fixed = TRUE)
  end <- strsplit(data$exonEnds[multi], ",", fixed = TRUE)
  junction <- Map(function(start, end, strand) {
    paste(strand, utils::head(end, -1L), utils::tail(start, -1L), sep = ":")
  }, start, end, data$strand[multi])
  unique(data.frame(junction = as.character(unlist(junction)),
                    gene = rep(data$name2[multi], lengths(junction))))
}
