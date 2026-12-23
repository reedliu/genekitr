annotationManifestURL <- function() {
  url <- getOption("genekitr.annotation_manifest_url",
                   paste0(web.url, "/info/gene/v2/staging/genes/latest.json"))
  if (!identical(url, FALSE)) url
}

sharedAnnotationURL <- function(org, hgVersion) {
  if (hgVersion == "v38" && org %in% names(entrezEnsemblPrefixes)) {
    annotationManifestURL()
  }
}

sharedAnnotation <- function(url, require_info = TRUE) {
  path <- publishedEntrezReference(url, require_info = require_info)
  index <- readPublishedEntrez(file.path(dirname(path), "latest.json"))
  if (is.null(index$gene_info_sha256)) {
    stop("The published reference lacks gene information.", call. = FALSE)
  }
  release <- list(date = index$date,
                  version = paste(index$version, substr(index$gene_info_sha256, 1L, 12L), sep = "-"),
                  mapping_sha256 = index$sha256, gene_info_sha256 = index$gene_info_sha256)
  list(path = path, release = release)
}

annotationLinks <- local({
  cached <- NULL
  function(reference, org, targets) {
    if (!identical(cached$snapshot, reference$snapshot)) {
      cached <<- list(snapshot = reference$snapshot, links = list())
    }
    links <- cached$links[[org]]
    ref <- reference$tables[[org]]
    for (target in setdiff(targets, names(links))) {
      lookup <- ref[ref$kind == target & !is.na(ref$entrezid),
                    c("entrezid", "key", "source"), drop = FALSE]
      if (target == "symbol") {
        official <- lookup$source %in% c("HGNC", "MGI")
        lookup <- lookup[official | !lookup$entrezid %in% lookup$entrezid[official], ]
      }
      if (target == "ensembl") {
        authority <- switch(org, hsapiens = "HGNC", mmusculus = "MGI", NULL)
        preferred <- unique(lookup[lookup$source %in% authority, , drop = FALSE])
        # A preferred link must be unique in both directions.
        conflict <- function(x) duplicated(x) | duplicated(x, fromLast = TRUE)
        pairs <- unique(lookup[c("entrezid", "key")])
        preferred <- preferred[!conflict(preferred$entrezid) &
                                 !preferred$key %in% pairs$key[conflict(pairs$key)], ]
      }
      lookup <- unique(lookup[c("entrezid", "key")])
      names(lookup)[2L] <- target
      if (target == "ensembl") attr(lookup, "preferred") <- preferred
      links[[target]] <- lookup
    }
    cached$links[[org]] <<- links
    links[targets]
  }
})

selectedAnnotationGenes <- function(audit) {
  unique(audit$candidates[audit$candidates$selected, c("row", "entrezid"), drop = FALSE])
}

joinAnnotationLinks <- function(genes, links, candidates = NULL) {
  for (target in names(links)) {
    genes <- merge(genes, links[[target]], by = "entrezid", all.x = TRUE, sort = FALSE)
    if (!is.null(candidates) && target %in% c("ensembl", "uniprot")) {
      # Preserve an explicitly matched Ensembl gene or protein from the input.
      direct <- candidates[candidates$selected & candidates$kind == target,
                           c("row", "entrezid", "key"), drop = FALSE]
      if (nrow(direct)) {
        gene_pair <- paste(genes$row, genes$entrezid)
        direct_pair <- paste(direct$row, direct$entrezid)
        matches <- paste(gene_pair, genes[[target]]) %in% paste(direct_pair, direct$key)
        genes <- genes[matches | !gene_pair %in% direct_pair, , drop = FALSE]
      }
    }
  }
  genes
}

# Direct input matches have already been restricted by joinAnnotationLinks().
# Only disambiguate reverse links for the same Entrez gene.
resolveEnsemblLinks <- function(genes, links, audit, unique_only) {
  if (is.null(links$ensembl) || !nrow(genes)) return(list(genes = genes, audit = audit))
  pairs <- unique(genes[c("row", "entrezid", "ensembl")])
  multi <- duplicated(pairs[c("row", "entrezid")]) |
    duplicated(pairs[c("row", "entrezid")], fromLast = TRUE)
  choices <- pairs[multi, , drop = FALSE]
  if (!nrow(choices)) return(list(genes = genes, audit = audit))
  primary <- attr(links$ensembl, "preferred")
  i <- match(choices$entrezid, primary$entrezid)
  choices$preferred <- !is.na(i) & choices$ensembl == primary$key[i]
  choices$authority <- ifelse(choices$preferred, primary$source[i], NA_character_)
  choices$selected <- !unique_only | choices$preferred
  if (unique_only || any(choices$preferred)) audit$ensembl_candidates <- choices
  if (unique_only) {
    k <- match(genes$entrezid, primary$entrezid)
    eligible <- genes$row %in% choices$row & !is.na(k)
    genes <- genes[!eligible | genes$ensembl == primary$key[k], , drop = FALSE]
  }
  list(genes = genes, audit = audit)
}

# Keep agreed gene fields, without inventing a single locus or protein.
collapseGeneRecords <- function(genes, coords) {
  multiple <- duplicated(genes$row) | duplicated(genes$row, fromLast = TRUE)
  if (!any(multiple)) return(genes)
  for (idx in split(which(multiple), genes$row[multiple])) {
    varying <- names(genes)[vapply(genes, function(x) length(unique(x[idx])) > 1L, logical(1))]
    if ("ensembl" %in% varying) varying <- union(varying, coords)
    genes[idx, varying] <- NA_character_
  }
  genes[!duplicated(genes$row), , drop = FALSE]
}

sharedTransId <- function(id, targets, org, unique_only, keep_na, url, use_orgdb,
                          ensembl_id, symbol_conflicts, alias_policy,
                          addinfo = FALSE, legacy_summaries = NULL) {
  bundle <- sharedAnnotation(url, require_info = addinfo)
  result <- evidenceEntrez(id, bundle$path, org, unique_only, keep_na, use_orgdb,
                           ensembl_id, symbol_conflicts, alias_policy, release = bundle$release)
  if (addinfo) {
    info <- loadSharedGeneInfo(bundle, org)
    has_summary <- "summary" %in% names(info)
    # Prefer the summary supplied with the selected annotation release.
    summaries <- if (has_summary) {
      function(ids) refseqSummaryByEntrez(info, ids, curated = TRUE)
    } else {
      legacy_summaries
    }
    original <- summaries
    summaries <- function(ids) fillGeneSummary(original(ids), ids, org)
    summary_source <- if (has_summary) {
      "shared Genekitr gene annotation"
    } else if (org %in% c("hsapiens", "mmusculus")) {
      "legacy Genekitr gene annotation"
    }
  }
  if (identical(targets, "entrezid")) {
    if (addinfo) {
      result$summary <- summaries(result$entrezid)
      attr(result, "summary_source") <- summary_source
    }
    attr(result, "annotation_version") <- bundle$release
    return(result)
  }

  audit <- attr(result, "mapping_audit")
  links <- annotationLinks(loadEntrezReference(bundle$path, verified = TRUE), org,
                           setdiff(targets, "entrezid"))
  mapped <- joinAnnotationLinks(selectedAnnotationGenes(audit), links, audit$candidates)
  resolved <- resolveEnsemblLinks(mapped, links, audit, unique_only)
  mapped <- resolved$genes
  audit <- resolved$audit
  keys <- c("row", targets)
  if (addinfo) {
    mapped$summary <- summaries(mapped$entrezid)
    mapped <- collapseMappedSummary(mapped, keys)
  } else {
    mapped <- unique(mapped[keys])
  }
  mapped <- mapped[rowSums(!is.na(mapped[targets])) > 0L, , drop = FALSE]
  counts <- tabulate(mapped$row, nbins = length(id))
  audit$status$status[audit$status$status == "matched" & counts == 0L] <- "unmatched"
  audit$status$status[counts > 1L] <- "ambiguous"
  if (unique_only) mapped <- mapped[counts[mapped$row] == 1L, , drop = FALSE]
  if (keep_na) {
    missing <- setdiff(seq_along(id), mapped$row)
    blank <- mapped[rep(NA_integer_, length(missing)), , drop = FALSE]
    blank$row <- missing
    mapped <- rbind(mapped, blank)
  }
  mapped <- mapped[order(mapped$row), , drop = FALSE]
  result <- data.frame(input_id = as.character(id)[mapped$row],
                       mapped[c(targets, if (addinfo) "summary")], row.names = NULL)
  if (addinfo) attr(result, "summary_source") <- summary_source
  attr(result, "mapping_audit") <- audit
  attr(result, "annotation_version") <- bundle$release
  result
}

loadSharedGeneInfo <- local({
  cached <- NULL
  function(bundle, org) {
    path <- file.path(dirname(bundle$path), "gene-info.tsv.gz")
    checksum <- bundle$release$gene_info_sha256
    if (!identical(cached$checksum, checksum)) {
      message("Loading the Genekitr gene information into memory. This may take a moment.")
      data <- utils::read.delim(path, colClasses = "character", na.strings = "", comment.char = "",
                               check.names = FALSE)
      fields <- c("organism", "entrezid", "ensembl", "gene_name", "chr", "start", "end",
                  "strand", "gene_biotype", "ncbi_alias", "omim", "hgnc_id")
      if ("summary" %in% names(data)) fields <- c(fields, "summary")
      if (!identical(names(data), fields) || anyNA(data[c("organism", "entrezid")]) ||
          !all(names(entrezEnsemblPrefixes) %in% data$organism)) {
        stop("Invalid gene information schema.", call. = FALSE)
      }
      data$width <- as.character(as.integer(data$end) - as.integer(data$start) + 1L)
      cached <<- list(checksum = checksum,
                      tables = split(data[c(fields[-1L], "width")], data$organism))
    }
    cached$tables[[org]]
  }
})

sharedGenInfo <- function(id, org, unique_only, keep_na, url, all_fields = TRUE,
                          add_summary = FALSE) {
  bundle <- sharedAnnotation(url)
  info <- loadSharedGeneInfo(bundle, org)
  reference <- loadEntrezReference(bundle$path, verified = TRUE)
  if (is.null(id)) {
    reportAnnotationVersion(paste0("shared gene annotation (", org, ")"), bundle$release)
    genes <- data.frame(entrezid = unique(info$entrezid))
    audit <- NULL
  } else {
    converted <- evidenceEntrez(id, bundle$path, org, unique_only, keep_na, FALSE, NULL,
                                "prioritize", "prioritize", release = bundle$release)
    audit <- attr(converted, "mapping_audit")
    genes <- selectedAnnotationGenes(audit)
  }
  targets <- c("symbol", "ensembl")
  if (all_fields) targets <- c(targets, "uniprot")
  links <- annotationLinks(reference, org, targets)
  genes <- joinAnnotationLinks(genes, links, audit$candidates)

  if (!is.null(id)) {
    resolved <- resolveEnsemblLinks(genes, links, audit, unique_only)
    genes <- resolved$genes
    audit <- resolved$audit
  }

  # Attach coordinates only for the same Entrez and Ensembl pair.
  details <- c("gene_name", "ncbi_alias", "omim", "hgnc_id")
  pair <- c("entrezid", "ensembl")
  coords <- c("chr", "start", "end", "width", "strand", "gene_biotype")
  if (all_fields) {
    details <- c(details, intersect("summary", names(info)))
  } else {
    details <- "gene_name"
    coords <- setdiff(coords, "width")
  }
  genes <- merge(genes, unique(info[c("entrezid", details)]), by = "entrezid", all.x = TRUE, sort = FALSE)
  genes <- merge(genes, unique(info[c(pair, coords)]), by = pair, all.x = TRUE, sort = FALSE)
  if (!is.null(id)) {
    if (unique_only && anyDuplicated(genes$row)) {
      multi <- duplicated(genes$row) | duplicated(genes$row, fromLast = TRUE)
      audit$alternative_records <- genes[multi, , drop = FALSE]
      genes <- collapseGeneRecords(genes, coords)
    }
    if (keep_na) {
      missing <- setdiff(seq_along(id), genes$row)
      blank <- genes[rep(NA_integer_, length(missing)), , drop = FALSE]
      blank$row <- missing
      genes <- rbind(genes, blank)
    }
    genes <- genes[order(genes$row), , drop = FALSE]
  } else {
    genes <- genes[order(as.numeric(genes$entrezid)), , drop = FALSE]
  }
  columns <- c("symbol", "entrezid", setdiff(targets, "symbol"), details[1L], coords, details[-1L])
  result <- genes[columns]
  if (add_summary && !"summary" %in% names(result)) {
    if ("summary" %in% names(info)) {
      result$summary <- refseqSummaryByEntrez(info, result$entrezid, curated = TRUE)
    } else {
      result$summary <- refseqSummaryByEntrez(legacySummaryTable(org, "v38"), result$entrezid)
    }
  }
  if (!is.null(id)) {
    result <- data.frame(input_id = as.character(id)[genes$row], result, row.names = NULL)
    attr(result, "mapping_audit") <- audit
  }
  rownames(result) <- NULL
  attr(result, "annotation_version") <- bundle$release
  if (add_summary) {
    attr(result, "summary_source") <- if ("summary" %in% names(info)) {
      "shared Genekitr gene annotation"
    } else if (org %in% c("hsapiens", "mmusculus")) {
      "legacy Genekitr gene annotation"
    }
  }
  result
}
