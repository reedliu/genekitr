qtlBxd <- function(gene, tissue, n, output) {
  if (!all(tolower(trimws(tissue)) == "liver")) {
    stop("The GeneNetwork BXD dataset covers 'Liver'.", call. = FALSE)
  }
  reference <- qtlBxdReference()
  traits <- reference$traits
  key <- toupper(sub("^(ENSMUST[0-9]+)\\.[0-9]+$", "\\1", gene, ignore.case = TRUE))
  found <- if (grepl("^ENSMUST[0-9]+$", key)) {
    which(toupper(traits$transcript) == key)
  } else {
    which(toupper(traits$gene) == key)
  }
  if (!length(found)) stop("The gene or transcript was not found in BXD liver.", call. = FALSE)
  found <- found[order(-traits$lrs[found], traits$transcript[found], na.last = TRUE)]
  result <- traits[found[seq_len(min(n, length(found)))], , drop = FALSE]
  result$tissue <- "Liver"
  result$status <- ifelse(is.na(result$lrs), "no_peak_reported", "peak_reported")
  chromosomes <- c(as.character(seq_len(19L)), "X", "Y")
  known_chr <- result$gene_chr %in% chromosomes & result$marker_chr %in% chromosomes
  same_chr <- result$status == "peak_reported" & known_chr & result$gene_chr == result$marker_chr
  result$peak_location <- ifelse(
    result$status == "no_peak_reported", "no_peak_reported",
    ifelse(!known_chr, "chromosome_unavailable",
           ifelse(same_chr, "same_chromosome", "different_chromosomes"))
  )
  result$distance_mb <- ifelse(same_chr, abs(result$marker_mb - result$gene_mb), NA_real_)
  columns <- c("gene", "tissue", "transcript", "peak_marker", "lrs",
               "additive", "mean_log2_rpkm", "status", "peak_location", "distance_mb")
  if (output == "full") columns <- c(columns, "gene_chr", "gene_mb", "marker_chr", "marker_mb")
  result <- result[columns]
  rownames(result) <- NULL
  attr(result, "provenance") <- reference$provenance
  result
}

qtlBxdReference <- function() {
  dataset <- "NIA-AgBXD-Liv_CD-rna-seq-0818"
  url <- paste0("https://genenetwork.org/api/v_pre1/traits/", dataset, ".json")
  cache <- file.path(tools::R_user_dir("genekitr", "cache"), "qtl", paste0(dataset, "-v1.rds"))
  fields <- c(gene = "Symbol", transcript = "Name", peak_marker = "Locus", lrs = "LRS",
              additive = "Additive", mean_log2_rpkm = "Mean", gene_chr = "Chr", gene_mb = "Mb",
              marker_chr = "Peak Chr", marker_mb = "Peak Mb")
  if (file.exists(cache)) {
    reference <- tryCatch(readRDS(cache), error = function(error) NULL)
    if (is.list(reference) && is.data.frame(reference$traits) &&
        identical(names(reference$traits), names(fields)) && nrow(reference$traits) > 0L &&
        identical(reference$provenance$dataset, dataset)) return(reference)
  }

  token <- trimws(Sys.getenv("GENENETWORK_TOKEN"))
  if (!nzchar(token) || grepl("[[:cntrl:][:space:]]", token)) {
    stop("Set GENENETWORK_TOKEN to your GeneNetwork access token for the first mouse query.",
         call. = FALSE)
  }
  message("Downloading GeneNetwork BXD liver traits on the first mouse query.")
  file <- tempfile(fileext = ".json")
  on.exit(unlink(file))
  handle <- curl::new_handle(connecttimeout = 10L, timeout = 90L, accept_encoding = "",
                            followlocation = FALSE,
                            httpheader = c(Authorization = paste("Bearer", token)))
  for (attempt in seq_len(2L)) {
    response <- tryCatch(curl::curl_fetch_disk(url, file, handle), error = identity)
    if (!inherits(response, "error") && !response$status_code %in% c(408L, 429L, 500L, 502L, 503L, 504L)) break
    unlink(file)
  }
  if (inherits(response, "error")) {
    stop("Could not download BXD liver traits: ", conditionMessage(response), call. = FALSE)
  }
  if (response$status_code %in% c(401L, 403L)) {
    stop("GeneNetwork denied access (HTTP ", response$status_code,
         "). Check that GENENETWORK_TOKEN is current and has access to BXD liver traits.",
         call. = FALSE)
  }
  if (response$status_code != 200L) {
    stop("GeneNetwork returned HTTP ", response$status_code, ".", call. = FALSE)
  }
  traits <- jsonlite::fromJSON(file)
  if (!is.data.frame(traits) || !nrow(traits) || !all(fields %in% names(traits)) ||
      anyNA(traits$Name) || anyDuplicated(traits$Name) ||
      !all(vapply(traits[c("LRS", "Additive", "Mean", "Mb", "Peak Mb")], is.numeric, logical(1L)))) {
    stop("GeneNetwork returned unexpected BXD liver traits.", call. = FALSE)
  }
  traits <- stats::setNames(traits[unname(fields)], names(fields))
  no_peak <- is.na(traits$lrs)
  traits$peak_marker[no_peak] <- NA_character_
  traits$marker_chr[no_peak] <- NA_character_
  traits$marker_mb[no_peak] <- NA_real_
  reference <- list(traits = traits, provenance = list(source = url, cohort = "BXD",
    dataset = dataset, tissue = "Liver", diet = "chow", assembly = "GRCm38/mm10",
    unit = "log2 RPKM", sha256 = digest::digest(file, algo = "sha256", file = TRUE)))

  if (dir.exists(dirname(cache)) || dir.create(dirname(cache), recursive = TRUE, showWarnings = FALSE)) {
    staging <- tempfile(tmpdir = dirname(cache))
    on.exit(unlink(staging), add = TRUE)
    tryCatch({
      saveRDS(reference, staging)
      file.rename(staging, cache)
    }, error = function(error) FALSE)
  }
  reference
}
