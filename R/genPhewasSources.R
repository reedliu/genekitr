phewasSources <- function() {
  list(
    ukb = list(label = "UK Biobank SAIGE", release = "SAIGE 2018", assembly = "GRCh37",
               population = "White British UK Biobank",
               base = "https://pheweb.org/UKB-SAIGE",
               reference = "https://pheweb.org/UKB-SAIGE/about",
               publication = "https://pubmed.ncbi.nlm.nih.gov/30104761/"),
    finngen = list(label = "FinnGen R13", release = "R13", assembly = "GRCh38",
                   population = "FinnGen", base = "https://r13.finngen.fi",
                   reference = "https://finngen.gitbook.io/documentation/methods/pheweb",
                   publication = "https://doi.org/10.1038/s41586-022-05473-8")
  )
}

phewasRefSnp <- function(id) {
  url <- function(x) paste0("https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/", substring(x, 3L))
  record <- phewasJson(url(id), refsnp = TRUE)
  if (!is.null(record$merged_snapshot_data)) {
    current <- currentSnpId(id, list())
    if (is.na(current$current)) {
      return(list(rsid = NA_character_, variants = NULL,
                  status = if (current$withdrawn) "withdrawn" else "rsid_not_found"))
    }
    id <- current$current
    record <- phewasJson(url(id), refsnp = TRUE)
  }
  if (is.null(record)) return(list(rsid = NA_character_, variants = NULL, status = "rsid_not_found"))
  if (!is.null(record$withdrawn_snapshot_data)) {
    return(list(rsid = NA_character_, variants = NULL, status = "withdrawn"))
  }
  snapshot <- record$primary_snapshot_data
  if (is.null(snapshot) || !identical(paste0("rs", record$refsnp_id), id)) {
    stop("dbSNP returned an unexpected RefSNP record.", call. = FALSE)
  }
  variants <- phewasPlacements(snapshot$placements_with_allele)
  list(rsid = id, variants = variants, status = "resolved")
}

phewasPlacements <- function(placements) {
  rows <- lapply(placements, function(placement) {
    info <- placement$placement_annot
    if (isTRUE(info$is_aln_opposite_orientation) || isTRUE(info$is_mismatch) ||
        !isTRUE(grepl("^NC_0000[0-9]{2}\\.[0-9]+$", placement$seq_id))) return(NULL)
    chrom <- as.integer(sub("^NC_0*([0-9]+)\\..*$", "\\1", placement$seq_id))
    if (!chrom %in% 1:24) return(NULL)
    chromosome <- c(as.character(1:22), "X", "Y")[chrom]
    builds <- vapply(info$seq_id_traits_by_assembly, function(x) {
      if (isTRUE(x$is_chromosome) && isTRUE(x$is_top_level) && !isTRUE(x$is_alt) &&
          !isTRUE(x$is_patch)) sub("\\..*$", "", x$assembly_name) else ""
    }, character(1L))
    builds <- unique(builds[builds %in% c("GRCh37", "GRCh38")])
    if (!length(builds)) return(NULL)
    dplyr::bind_rows(lapply(placement$alleles, function(allele) {
      a <- allele$allele$spdi
      if (!identical(a$seq_id, placement$seq_id) || !is.numeric(a$position) ||
          length(a$position) != 1L || !is.finite(a$position) || a$position < 0 ||
          is.null(a$deleted_sequence) || is.null(a$inserted_sequence) ||
          !all(grepl("^[ACGT]$", c(a$deleted_sequence, a$inserted_sequence))) ||
          a$deleted_sequence == a$inserted_sequence) return(NULL)
      data.frame(assembly = builds, chromosome = chromosome, position = a$position + 1,
                 ref = a$deleted_sequence, alt = a$inserted_sequence)
    }))
  })
  placements <- unique(dplyr::bind_rows(rows))
  if (nrow(placements)) {
    placements$key <- with(placements, paste(chromosome, sprintf("%.0f", position), ref, alt, sep = ":"))
  }
  placements
}

phewasUrl <- function(provider, variant, api = FALSE) {
  key <- sub(":([ACGT]):([ACGT])$", "-\\1-\\2", variant$key)
  paste0(provider$base, if (api) "/api/variant/" else "/variant/", key)
}

phewasQuery <- function(input, id, provider, variant) {
  payload <- phewasJson(phewasUrl(provider, variant, api = TRUE))
  rows <- phewasRows(input, id, provider, variant, "variant_not_found")
  if (is.null(payload)) return(rows)
  ukb <- identical(provider$assembly, "GRCh37")
  returned <- if (ukb) payload else payload$variant
  observed <- paste(returned$chrom %||% returned$chr, sprintf("%.0f", returned$pos),
                    returned$ref, returned$alt, sep = ":")
  if (!identical(observed, variant$key)) stop("The portal returned a different variant.", call. = FALSE)
  entries <- if (ukb) payload$phenos else payload$results
  if (is.list(entries) && !length(entries)) {
    rows$status <- "no_phenotypes"
    return(rows)
  }
  if (!is.data.frame(entries) || !all(c("phenocode", "phenostring", "pval") %in% names(entries)) ||
      anyDuplicated(entries$phenocode) || anyNA(entries$phenocode) ||
      any(!nzchar(entries$phenocode))) {
    stop("Unexpected phenotype data from the portal.", call. = FALSE)
  }
  rows <- rows[rep(1L, nrow(entries)), , drop = FALSE]
  rows$phenotype_id <- as.character(entries$phenocode)
  rows$trait <- entries$phenostring
  text <- function(column) if (column %in% names(entries)) as.character(entries[[column]]) else NA_character_
  number <- function(column) suppressWarnings(as.numeric(text(column)))
  rows$category <- text("category")
  rows$effect_allele <- variant$alt
  rows$beta <- number("beta")
  rows$se <- number("sebeta")
  rows$cases <- number(if (ukb) "num_cases" else "n_case")
  rows$controls <- number(if (ukb) "num_controls" else "n_control")
  rows$sample_size <- if (ukb) rows$cases + rows$controls else number("n_sample")
  quantitative <- rows$category %in% "Quantitative endpoints"
  rows$effect_scale <- ifelse(quantitative, "source trait scale", "log odds")
  rows$cases[quantitative] <- rows$controls[quantitative] <- NA_real_
  p <- entries$pval
  if (!is.numeric(p) && !all(is.na(p))) stop("The portal returned invalid P values.", call. = FALSE)
  if (any(!is.na(p) & (!is.finite(p) | p < 0 | p > 1))) {
    stop("The portal returned invalid P values.", call. = FALSE)
  }
  rows$p <- ifelse(is.na(p), NA_character_, sprintf("%.15g", p))
  score <- rep(NA_real_, length(p))
  take <- which(p > 0)
  score[take] <- -log10(p[take])
  source_log <- number("mlogp")
  small <- which(!is.na(p) & p < .Machine$double.xmin & is.finite(source_log) & source_log > 300)
  score[small] <- source_log[small]
  exponent <- -ceiling(source_log[small])
  rows$p[small] <- paste0(format(10^(-source_log[small] - exponent), digits = 5, trim = TRUE),
                         "e", exponent)
  rows$neg_log10_p <- score
  rows$status <- ifelse(is.na(p), "p_unavailable",
                        ifelse(is.na(score), "p_underflow", "reported"))
  if (ukb) rows$status[entries$trait_is_bad %in% TRUE] <- "source_flagged"
  rows[order(rows$status != "reported", -rows$neg_log10_p, rows$phenotype_id), , drop = FALSE]
}

phewasJson <- function(url, refsnp = FALSE) {
  for (attempt in seq_len(2L)) {
    response <- tryCatch(curl::curl_fetch_memory(url,
      curl::new_handle(connecttimeout = 5L, timeout = 15L, accept_encoding = "")), error = identity)
    if (!inherits(response, "error") &&
        !response$status_code %in% c(408L, 500L, 502L, 503L, 504L)) break
  }
  if (inherits(response, "error")) stop(conditionMessage(response), call. = FALSE)
  if (refsnp) return(snpDecode(response, url, body = NULL, allow_missing = TRUE))
  contextJsonResponse(response)
}
