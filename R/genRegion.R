#' Find genes and regulatory evidence in a genomic region
#'
#' @param id Gene symbols, Ensembl gene IDs, genomic intervals such as
#'   \code{"chr10:112945000-112980000"}, or a data frame with \code{chr},
#'   \code{start} and \code{end} columns (such as ATAC-seq peak intervals).
#' @param org Use \code{"human"} for GRCh38 or \code{"mouse"} for GRCm39.
#' @param flank Bases to include on each side of the input, default 25000.
#' @param cell Cell type. Use \code{"OPC"} for the human fetal neocortex
#'   oligodendrocyte precursor cell tracks.
#' @param bed Set to \code{TRUE} for zero-based, half-open data-frame input.
#' @param stage Mouse forebrain stage or stages. Choose E11.5 through E16.5
#'   in one-day increments, or P0. Setting this argument selects forebrain.
#'   With \code{region = "forebrain"} and no stage, all seven stages are queried.
#' @param region Anatomical source. Use \code{"forebrain"} for mouse ENCODE
#'   developmental ATAC-seq. Legacy scripts can still use
#'   \code{cell = "forebrain"}.
#' @param cpg Set to \code{TRUE} to read indexed CpG sites for human fetal OPCs.
#' @param contacts Optional BEDPE data frame with \code{chr1}, \code{start1},
#'   \code{end1}, \code{chr2}, \code{start2}, and \code{end2}. Coordinates
#'   are zero-based and half-open. The query uses within-chromosome contacts
#'   with both anchors in its window. Leave \code{cell} unset for this input.
#' @param contact_info A list with \code{assembly}, \code{cell}, \code{source}
#'   and \code{resolution_bp} for the BEDPE table. The assembly must match
#'   the query. Resolution records the source resolution in bases.
#' @return A data frame with one-based, closed positions, feature types,
#'   source and gene labels. For contact rows, `start` and `end` locate the
#'   cCRE-overlapping bin. The `target_start` and `target_end` columns locate
#'   the TSS-containing bin. For promoter rows they give the TSS itself.
#'   The \code{regions} attribute records the display windows. The
#'   \code{provenance} attribute records assembly and data sources. CpG
#'   queries add methylation fractions (0 to 1) and read coverage.
#' @details RefSeq genes and transcript TSSs are obtained from UCSC. Promoters
#'   span 2 kb upstream and 500 bp downstream of each TSS on its strand.
#'   Human queries include ENCODE4 candidate cis-regulatory elements (cCREs).
#'   Mouse forebrain rows give conservative IDR ATAC peak spans with their
#'   developmental stage and experiment accession. These are bulk tissue
#'   tracks. GRCm39 peaks retain a unique, reversible conversion from mm10.
#'   With \code{cell = "OPC"}, the first query downloads published processed
#'   ATAC, cCRE, low-methylated region (LMR) and PLAC-seq tracks. LMRs
#'   are intervals called by the authors from whole-genome bisulfite sequencing.
#'   Use \code{cpg = TRUE} with Rsamtools, GenomicRanges and IRanges to
#'   look up individual CpG positions by Tabix index.
#'   A contact is shown when one anchor
#'   overlaps a RefSeq TSS and the other overlaps a study cCRE, with both
#'   anchors in the display window. The gene label comes from the TSS overlap.
#'   Contacts guide candidate selection. The study tracks are from midgestation.
#'   Use matching assembly coordinates for intervals and peaks. Each window
#'   is limited to 5 Mb. In a batch, overlapping windows can share a UCSC
#'   request, and distinct requests run with bounded concurrency.
#' @seealso \code{\link{plotRegion}()}, \code{\link{genBind}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#genregion}{Online function guide}
#' @examples
#' \donttest{
#' genRegion("TCF7L2", cell = "OPC")
#' genRegion("chr10:112945000-113031000", flank = 0, cell = "OPC")
#' genRegion("Tcf7l2", org = "mouse", region = "forebrain")
#' genRegion("Tcf7l2", org = "mouse", stage = c("E11.5", "E16.5", "P0"))
#' }
#' @export
genRegion <- function(id, org = c("human", "mouse"), flank = 25000L, cell = NULL, bed = FALSE,
                      stage = NULL, region = NULL, cpg = FALSE, contacts = NULL, contact_info = NULL) {
  org <- match.arg(org)
  if (!is.null(contacts) && !is.null(cell)) {
    stop("Set the contact cell in 'contact_info' when supplying BEDPE data.", call. = FALSE)
  }
  if (!is.numeric(flank) || is.complex(flank) || length(flank) != 1L ||
      !is.finite(flank) || flank < 0 || flank != floor(flank)) {
    stop("Supply a nonnegative whole number of bases in 'flank'.", call. = FALSE)
  }
  if (!is.logical(bed) || length(bed) != 1L || is.na(bed)) stop("Choose TRUE or FALSE for 'bed'.", call. = FALSE)
  if (org == "mouse" && !is.null(cell)) {
    if (!is.null(region)) stop("For mouse forebrain, supply only 'region'.", call. = FALSE)
    region <- cell
    cell <- NULL
  }
  if (!is.null(region)) {
    if (org != "mouse") stop("For human fetal OPC tracks, use cell = 'OPC'.", call. = FALSE)
    region <- regionBiosample(region, "region", "mouse", "forebrain")
  }
  if (!is.null(cell)) {
    cell <- regionBiosample(cell, "cell", "human", "OPC", c(oligodendrocyteprecursorcell = "OPC"))
  }
  if (!is.logical(cpg) || length(cpg) != 1L || is.na(cpg)) {
    stop("Choose TRUE or FALSE for 'cpg'.", call. = FALSE)
  }
  if (cpg && !identical(cell, "OPC")) stop("Use cpg = TRUE with cell = 'OPC'.", call. = FALSE)
  forebrain <- org == "mouse" && (!is.null(stage) || !is.null(region))
  stages <- regionStages(stage, forebrain)
  assembly <- if (org == "human") "GRCh38" else "GRCm39"
  genome <- if (org == "human") "hg38" else "mm39"
  imported <- regionContactInput(contacts, contact_info, assembly)
  intervals <- regionInput(id, org, assembly, bed)
  chrom_sizes <- regionChromSizes(genome)
  sizes <- unname(chrom_sizes[intervals$chr])
  if (anyNA(sizes) || any(intervals$end > sizes)) {
    stop("Unknown chromosome or interval outside ", assembly, ": ",
         paste(intervals$query[is.na(sizes) | intervals$end > sizes], collapse = ", "), call. = FALSE)
  }
  intervals$left <- pmax(1, intervals$start - flank)
  intervals$right <- pmin(sizes, intervals$end + flank)
  if (any(intervals$right - intervals$left + 1 > 5000000)) {
    stop("Keep each display window within 5 Mb. Reduce 'flank' or query a shorter interval.", call. = FALSE)
  }
  if (!is.null(imported)) {
    for (side in c("1", "2")) {
      limit <- unname(chrom_sizes[imported$data[[paste0("chr", side)]]])
      if (anyNA(limit) || any(imported$data[[paste0("end", side)]] > limit)) {
        stop("A BEDPE contact lies outside the query assembly.", call. = FALSE)
      }
    }
  }
  study <- if (identical(cell, "OPC")) regionOpcTracks()
  mouse_tracks <- if (forebrain) regionForebrainTracks()
  window_key <- paste(intervals$chr, intervals$left, intervals$right)
  first <- match(unique(window_key), window_key)
  sites <- if (cpg) regionOpcCpg(intervals[first, , drop = FALSE])
  requests <- data.frame(track = "ncbiRefSeq", chr = intervals$chr[first],
    left = pmax(1, intervals$left[first] - 2000), right = pmin(sizes[first], intervals$right[first] + 2000))
  if (org == "human") {
    requests <- rbind(requests, data.frame(track = "cCREregistry", chr = intervals$chr[first],
      left = intervals$left[first], right = intervals$right[first]))
  }
  annotations <- regionUcscBatch(genome, requests)
  evidence <- lapply(seq_along(first), function(j) {
    i <- first[j]
    query <- intervals[i, ]
    chr <- query$chr
    left <- query$left
    right <- query$right
    genes <- regionGenes(annotations[[j]], chr, left, right, sizes[i])
    ccre <- if (org == "human") {
      data <- annotations[[length(first) + j]]
      if (nrow(data)) data <- data[data$chromStart < right & data$chromEnd >= left, , drop = FALSE]
      if (nrow(data)) regionRows("cCRE", data$name, chr, data$chromStart + 1, data$chromEnd,
                                 "ENCODE4", classification = data$cCRE_class)
    }
    opc <- if (!is.null(study)) regionOpcRows(study, genes, chr, left, right)
    anchors <- attr(opc, "anchors")
    external <- if (!is.null(imported)) {
      anchors <- regionContactAnchors(imported$data, chr, left, right)
      regionOpcContacts(anchors, genes, chr, type = "Contact", source = imported$info$source)
    }
    methylation <- if (cpg) sites[[j]]
    atac <- if (forebrain) regionForebrainRows(mouse_tracks, stages, chr, left, right)
    result <- dplyr::bind_rows(genes, ccre, opc, external, atac, methylation)
    if (!is.null(anchors)) {
      attr(result, "link_input") <- list(refseq = annotations[[j]], anchors = anchors)
    }
    result
  })
  window_id <- match(window_key, window_key[first])
  rows <- lapply(seq_len(nrow(intervals)), function(i) {
    query <- intervals[i, ]
    input <- regionRows("Query", query$query, query$chr, query$start, query$end, "Input")
    result <- dplyr::bind_rows(input, evidence[[window_id[i]]])
    cbind(query = query$query, result)
  })
  out <- dplyr::bind_rows(rows)
  attr(out, "regions") <- intervals
  if (!is.null(study) || !is.null(imported)) {
    attr(out, "link_inputs") <- stats::setNames(lapply(evidence, attr, which = "link_input"), window_key[first])
  }
  attr(out, "provenance") <- list(assembly = assembly, genome = genome, genes = "UCSC ncbiRefSeq",
    ccre = if (org == "human") "ENCODE4 cCREregistry",
    cell = cell, region = if (forebrain) "forebrain",
    study = if (!is.null(study)) "10.1038/s41586-026-10987-6",
    methylation = if (!is.null(study)) c("OPC LMR", if (cpg) "OPC CpG"),
    forebrain = if (forebrain) regionForebrainCatalog()[stages, , drop = FALSE],
    retrieved = format(Sys.time(), "%Y-%m-%d", tz = "UTC"))
  if (!is.null(imported)) attr(out, "provenance")$contact_info <- imported$info
  out
}

regionBiosample <- function(value, arg, org, label, aliases = NULL) {
  guide <- paste0("listBiosamples(source = 'region', org = '", org, "')")
  if (!is.character(value) || length(value) != 1L || !is.null(dim(value)) ||
      is.na(value) || !nzchar(trimws(value))) {
    stop("Supply one name in '", arg, "'. Run ", guide, ".", call. = FALSE)
  }
  biosampleMatch(value, label, arg, guide, aliases = aliases)
}

regionForebrainCatalog <- function() {
  stage <- c("E11.5", "E12.5", "E13.5", "E14.5", "E15.5", "E16.5", "P0")
  data.frame(stage = stage, experiment = c("ENCSR273UFV", "ENCSR559FAJ", "ENCSR903GMO",
    "ENCSR810HQR", "ENCSR976LWP", "ENCSR836PUC", "ENCSR310MLB"),
    file = c("ENCFF337QKU", "ENCFF822ZQE", "ENCFF268NCW", "ENCFF776MOH", "ENCFF116TWU",
             "ENCFF477UEA", "ENCFF624GUH"), row.names = stage)
}

regionStages <- function(stage, forebrain) {
  if (!forebrain) {
    if (!is.null(stage)) stop("'stage' is available for mouse forebrain.", call. = FALSE)
    return(NULL)
  }
  choices <- regionForebrainCatalog()$stage
  if (is.null(stage)) return(choices)
  if (!is.character(stage) || !length(stage) || anyNA(stage) || !is.null(dim(stage))) {
    stop("Supply mouse forebrain stage names such as 'E16.5' or 'P0'.", call. = FALSE)
  }
  stage <- toupper(trimws(stage))
  if (any(!stage %in% choices)) {
    stop("Unknown mouse forebrain stage. Choose ", paste(choices, collapse = ", "), ".", call. = FALSE)
  }
  choices[choices %in% stage]
}

regionForebrainTracks <- local({
  tracks <- NULL
  function() {
    if (is.null(tracks)) {
      path <- system.file("extdata", "region", "mouse-forebrain-atac.rds", package = "genekitr",
                          mustWork = TRUE)
      tracks <<- readRDS(path)
    }
    tracks
  }
})

regionForebrainRows <- function(tracks, stages, chr, left, right) {
  catalog <- regionForebrainCatalog()
  dplyr::bind_rows(lapply(stages, function(stage) {
    data <- tracks[[stage]]
    data <- data[data$chr == chr & data$start <= right & data$end >= left, , drop = FALSE]
    rows <- regionRows("ATAC peak", paste0(chr, ":", data$start, "-", data$end), chr,
                       data$start, data$end, paste("ENCODE", catalog[stage, "experiment"]))
    rows$stage <- rep(stage, nrow(rows))
    rows
  }))
}

regionInput <- function(id, org, assembly, bed) {
  if (is.data.frame(id)) {
    if (!all(c("chr", "start", "end") %in% names(id)) || !nrow(id) ||
        !is.character(id$chr) || !is.numeric(id$start) || !is.numeric(id$end) ||
        is.complex(id$start) || is.complex(id$end) || !is.null(dim(id$start)) || !is.null(dim(id$end))) {
      stop("Supply a data frame with character 'chr' and numeric 'start' and 'end'.", call. = FALSE)
    }
    intervals <- data.frame(chr = id$chr, start = id$start + as.integer(bed), end = id$end)
  } else {
    if (bed || !is.character(id) || !length(id) || !is.null(dim(id)) || anyNA(id) || any(!nzchar(trimws(id)))) {
      stop("Supply gene names, genomic intervals, or a peak data frame.", call. = FALSE)
    }
    species <- if (org == "human") "homo_sapiens" else "mus_musculus"
    intervals <- dplyr::bind_rows(lapply(unique(trimws(id)), function(value) {
      if (grepl(":", value, fixed = TRUE)) {
        parts <- regmatches(value, regexec("^([[:alnum:]_.]+):([0-9]+)-([0-9]+)$", gsub(",", "", value)))[[1L]]
        if (!length(parts)) stop("Use an interval such as 'chr10:112945000-112980000'.", call. = FALSE)
        return(data.frame(chr = parts[2L], start = as.numeric(parts[3L]), end = as.numeric(parts[4L]), query = value))
      }
      route <- if (grepl("^ENS[A-Z]*G[0-9]+([.][0-9]+)?$", value)) {
        paste0("id/", sub("[.][0-9]+$", "", value))
      } else paste0("symbol/", species, "/", utils::URLencode(value, reserved = TRUE))
      info <- contextJson(paste0("https://rest.ensembl.org/lookup/", route),
                          c(`content-type` = "application/json"))
      if (!identical(info$assembly_name, assembly) || !identical(info$species, species) ||
          !identical(info$object_type, "Gene")) {
        stop("No gene in ", assembly, " for '", value, "'.", call. = FALSE)
      }
      data.frame(chr = info$seq_region_name, start = info$start, end = info$end, query = value)
    }))
  }
  if (anyNA(intervals$chr)) stop("Supply a chromosome for each interval.", call. = FALSE)
  intervals$chr <- sub("^chr", "", trimws(intervals$chr), ignore.case = TRUE)
  mito <- toupper(intervals$chr) %in% c("M", "MT")
  intervals$chr[mito] <- "M"
  intervals$chr <- paste0("chr", intervals$chr)
  positions <- c(intervals$start, intervals$end)
  if (any(!grepl("^chr[[:alnum:]_.]+$", intervals$chr)) ||
      any(!is.finite(positions) | positions < 1 | positions != floor(positions)) ||
      any(intervals$end < intervals$start)) {
    stop("Invalid chromosome or interval bounds.", call. = FALSE)
  }
  if (!"query" %in% names(intervals)) {
    intervals$query <- paste0(intervals$chr, ":", sprintf("%.0f", intervals$start), "-",
                              sprintf("%.0f", intervals$end))
  }
  unique(intervals)
}

regionRows <- function(type, id, chr, start, end, source, gene = NA_character_,
                       strand = NA_character_, classification = NA_character_,
                       target_start = NA_real_, target_end = NA_real_) {
  n <- length(start)
  data.frame(type = rep_len(type, n), id = rep_len(id, n), chr = rep_len(chr, n), start = start,
             end = end, gene = rep_len(gene, n), strand = rep_len(strand, n),
             classification = rep_len(classification, n), source = rep_len(source, n),
             target_start = rep_len(target_start, n), target_end = rep_len(target_end, n))
}

regionChromSizes <- local({
  cache <- new.env(parent = emptyenv())
  function(genome) {
    if (is.null(cache[[genome]])) {
      response <- contextJson("https://api.genome.ucsc.edu/list/chromosomes", c(genome = genome))
      sizes <- unlist(response$chromosomes)
      if (!identical(response$genome, genome) || !length(sizes)) {
        stop("UCSC did not return chromosome sizes for ", genome, ".", call. = FALSE)
      }
      cache[[genome]] <- sizes
    }
    cache[[genome]]
  }
})

regionGenes <- function(data, chr, left, right, size, annotation = "RefSeq") {
  if (!nrow(data)) return(NULL)
  genes <- dplyr::summarise(data, txStart = min(.data$txStart), txEnd = max(.data$txEnd),
                            .by = c("name2", "strand"))
  genes <- genes[genes$txStart < right & genes$txEnd >= left, , drop = FALSE]
  tss <- ifelse(data$strand == "-", data$txEnd, data$txStart + 1)
  upstream <- ifelse(data$strand == "-", 500, 2000)
  downstream <- ifelse(data$strand == "-", 2000, 500)
  promoters <- unique(regionRows("Promoter", paste0(data$name2, ":", tss), chr,
    pmax(1, tss - upstream), pmin(size, tss + downstream), paste(annotation, "TSS"), gene = data$name2,
    strand = data$strand, target_start = tss, target_end = tss))
  dplyr::bind_rows(regionRows("Gene", genes$name2, chr, genes$txStart + 1, genes$txEnd,
                             paste("UCSC", annotation), gene = genes$name2, strand = genes$strand),
                   promoters[promoters$start <= right & promoters$end >= left, , drop = FALSE])
}

regionOpcTracks <- function() {
  files <- c(atac = "OPC.ATAC.browser.sort.bed.gz", ccre = "OPC.cCRE.browser.sort.bed.gz",
             plac = "Oligo_100bp.fastp.60mil.FRIP.2k.2.arcplot.gz", lmr = "OPC.LMR.browser.sort.bed.gz")
  directory <- regionOpcCache()
  tracks <- lapply(files, function(file) {
    path <- file.path(directory, file)
    downloaded <- !file.exists(path)
    if (downloaded) {
      message("Downloading published OPC track ", file, ".")
      temporary <- tempfile(tmpdir = directory)
      on.exit(unlink(temporary), add = TRUE)
      curl::curl_download(regionOpcUrl(file), temporary,
                          handle = curl::new_handle(connecttimeout = 8, timeout = 60))
      path <- temporary
    }
    con <- gzfile(path, open = "rt")
    data <- tryCatch(utils::read.delim(con, header = FALSE, comment.char = "", quote = ""),
                     finally = close(con))
    if (ncol(data) < 4L || !nrow(data) || !is.numeric(data[[2L]]) || !is.numeric(data[[3L]]) ||
        any(!is.finite(data[[2L]]) | !is.finite(data[[3L]]) | data[[2L]] < 0 | data[[3L]] <= data[[2L]])) {
      stop("The published OPC track has unexpected fields.", call. = FALSE)
    }
    if (downloaded && !file.rename(temporary, file.path(directory, file)) &&
        !file.exists(file.path(directory, file))) {
      stop("Could not save the OPC track in the cache.", call. = FALSE)
    }
    data
  })
  tracks
}

regionOpcRows <- function(study, genes, chr, left, right) {
  select <- function(data) data[data$V1 == chr & data$V2 < right & data$V3 >= left, , drop = FALSE]
  atac <- select(study$atac)
  ccre <- select(study$ccre)
  prefix <- "Human fetal OPC"
  rows <- dplyr::bind_rows(
    regionRows("OPC ATAC", paste0(atac$V1, ":", atac$V2 + 1), chr, atac$V2 + 1, atac$V3, prefix),
    regionRows("OPC cCRE", paste0(ccre$V1, ":", ccre$V2 + 1), chr, ccre$V2 + 1, ccre$V3, prefix)
  )
  if (!is.null(study$lmr)) {
    lmr <- select(study$lmr)
    rows <- dplyr::bind_rows(rows, regionRows("OPC LMR", paste0(lmr$V1, ":", lmr$V2 + 1, "-", lmr$V3),
      chr, lmr$V2 + 1, lmr$V3, "Human fetal OPC WGBS"))
  }
  plac <- select(study$plac)
  anchors <- regionOpcAnchors(plac, ccre, chr, left, right)
  out <- unique(dplyr::bind_rows(rows, regionOpcContacts(anchors, genes, chr)))
  attr(out, "anchors") <- anchors
  out
}

regionOpcAnchors <- function(plac, ccre, chr, left, right) {
  if (!nrow(ccre) || !nrow(plac)) {
    return(data.frame(tss_start = numeric(), tss_end = numeric(), start = numeric(), end = numeric()))
  }
  matches <- stringr::str_match(plac$V4, "^([^:]+):([0-9]+)-([0-9]+),")
  if (anyNA(matches[, 1L])) stop("The published OPC contact format has changed.", call. = FALSE)
  a <- plac$V2 + 1
  b <- as.numeric(matches[, 3L]) + 1
  b_end <- as.numeric(matches[, 4L])
  inside <- matches[, 2L] == chr & a >= left & plac$V3 <= right &
    b >= left & b_end <= right & (a != b | plac$V3 != b_end)
  anchors <- unique(rbind(
    data.frame(tss_start = a[inside], tss_end = plac$V3[inside], start = b[inside], end = b_end[inside]),
    data.frame(tss_start = b[inside], tss_end = b_end[inside], start = a[inside], end = plac$V3[inside])
  ))
  overlaps <- vapply(seq_len(nrow(anchors)), function(i) {
    any(ccre$V2 < anchors$end[i] & ccre$V3 >= anchors$start[i])
  }, logical(1L))
  anchors[overlaps, , drop = FALSE]
}

regionOpcContacts <- function(anchors, genes, chr, type = "OPC contact", source = "Human fetal OPC PLAC-seq") {
  promoters <- genes[which(genes$type == "Promoter"), , drop = FALSE]
  if (!NROW(promoters) || !nrow(anchors)) return(NULL)
  links <- lapply(seq_len(nrow(anchors)), function(i) {
    anchor <- anchors[i, ]
    tss <- promoters$target_start
    promoters_hit <- which(tss >= anchor$tss_start & tss <= anchor$tss_end)
    if (!length(promoters_hit)) return(NULL)
    hits <- promoters[promoters_hit, , drop = FALSE]
    regionRows(type, paste0(anchor$tss_start, "-", anchor$start, ":", hits$gene), chr,
               rep(anchor$start, nrow(hits)), rep(anchor$end, nrow(hits)),
               source, gene = hits$gene, strand = hits$strand,
               target_start = anchor$tss_start, target_end = anchor$tss_end)
  })
  unique(dplyr::bind_rows(links))
}
