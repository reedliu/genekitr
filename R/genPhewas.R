#' Look up cohort-wide phenotype associations for a human variant
#'
#' Query UK Biobank SAIGE and FinnGen R13 using assembly-specific dbSNP alleles.
#' @param rsid One or more human dbSNP rsIDs.
#' @param source One or both of \code{"ukb"} and \code{"finngen"}.
#' @param output Use \code{"simple"} for associations and their coverage status
#'   or \code{"full"} for coordinates, standard errors and source links.
#' @return A data frame. \code{p} stores P values as text to preserve very small values.
#'   For very small FinnGen values, \code{p} is represented to the precision of
#'   the source's \code{neg_log10_p}. The \code{queries} attribute gives coverage
#'   and lookup problems. \code{provenance} gives the cohort versions, dbSNP
#'   placements and retrieval date.
#' @details FinnGen lists more phenotypes than it supplies numerical results
#'   for in its public variant response. \code{p_unavailable} means the portal
#'   supplied no numerical P value. \code{source_flagged} carries the source's
#'   UK Biobank trait flag. \code{source_unavailable} identifies request or
#'   response failures. \code{variant_not_found} refers to the portal lookup.
#'   \code{beta} is the signed effect for \code{effect_allele}, with its scale
#'   in \code{effect_scale}. The audit's \code{reported} count excludes flagged
#'   rows. Queries require internet access to dbSNP and the selected portals.
#'   Read the original phenotype definitions before comparing cohorts.
#'   Results carry source P values. Cross-phenotype adjustment requires
#'   a defined family of tests and its full coverage.
#' @seealso \code{\link{genVariant}()}, \code{\link{plotPhewas}()}, \code{\link{genQtl}()},
#'   \code{\link{genGwas}()}\cr
#'   \href{https://reedliu.github.io/genekitr/variants.html#genphewas}{Online function guide}
#' @examples
#' \dontrun{
#' x <- genPhewas("rs174546", output = "full")
#' subset(x, grepl("cholelithiasis", trait, ignore.case = TRUE))
#' attr(x, "queries")
#' plotPhewas(x, n = 8)
#' }
#' @export
genPhewas <- function(rsid, source = c("ukb", "finngen"),
                      output = c("simple", "full")) {
  if (!is.character(rsid) || !length(rsid) || !is.null(dim(rsid)) || anyNA(rsid) ||
      !all(isSnpId(tolower(trimws(rsid))))) {
    stop("Supply one or more human dbSNP rsIDs such as 'rs174546'.", call. = FALSE)
  }
  source <- match.arg(source, several.ok = TRUE)
  output <- match.arg(output)
  providers <- phewasSources()[source]
  ids <- unique(tolower(trimws(rsid)))
  results <- queries <- placements <- list()
  for (id in ids) {
    resolved <- tryCatch(phewasRefSnp(id), error = identity)
    if (!inherits(resolved, "error") && NROW(resolved$variants)) {
      placements[[id]] <- data.frame(rsid = resolved$rsid, resolved$variants)
    }
    for (label in source) {
      provider <- providers[[label]]
      if (inherits(resolved, "error")) {
        variants <- NULL
        status <- "annotation_unavailable"
        problem <- conditionMessage(resolved)
      } else {
        variants <- resolved$variants
        if (NROW(variants)) {
          variants <- variants[variants$assembly == provider$assembly, , drop = FALSE]
        }
        status <- if (resolved$status == "resolved") "no_supported_placement" else resolved$status
        problem <- NA_character_
      }
      if (!NROW(variants)) {
        rows <- phewasRows(id, if (inherits(resolved, "error")) NA_character_ else resolved$rsid,
                           provider, status = status)
        results[[length(results) + 1L]] <- rows
        queries[[length(queries) + 1L]] <- phewasAudit(rows, problem)
        next
      }
      for (i in seq_len(nrow(variants))) {
        variant <- variants[i, , drop = FALSE]
        result <- tryCatch(phewasQuery(id, resolved$rsid, provider, variant), error = identity)
        problem <- NA_character_
        if (inherits(result, "error")) {
          problem <- conditionMessage(result)
          result <- phewasRows(id, resolved$rsid, provider, variant, "source_unavailable")
        }
        results[[length(results) + 1L]] <- result
        queries[[length(queries) + 1L]] <- phewasAudit(result, problem)
      }
    }
  }
  result <- dplyr::bind_rows(results)
  rownames(result) <- NULL
  audit <- dplyr::bind_rows(queries)
  if (any(!is.na(audit$problem))) {
    warning("Some PheWAS queries could not be completed. See attr(x, 'queries').",
            call. = FALSE)
  }
  if (output == "simple") {
    result[c("input_rsid", "assembly", "chromosome", "position", "ref", "alt", "se",
             "sample_size", "category", "source_url")] <- NULL
  }
  attr(result, "queries") <- audit
  attr(result, "provenance") <- list(
    cohorts = providers, dbsnp = "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/",
    dbsnp_placements = unique(dplyr::bind_rows(placements)),
    retrieved = format(Sys.time(), "%Y-%m-%d", tz = "UTC")
  )
  result
}

phewasRows <- function(input, id, provider, variant = NULL, status = "reported") {
  marker <- function(field, fallback) variant[[field]] %||% fallback
  data.frame(input_rsid = input, rsid = id, cohort = provider$label, assembly = provider$assembly,
    chromosome = marker("chromosome", NA_character_), position = marker("position", NA_real_),
    ref = marker("ref", NA_character_), alt = marker("alt", NA_character_),
    variant = marker("key", NA_character_), phenotype_id = NA_character_,
    trait = NA_character_, category = NA_character_, effect_allele = NA_character_,
    effect_scale = NA_character_, beta = NA_real_, se = NA_real_, cases = NA_real_,
    controls = NA_real_, sample_size = NA_real_, p = NA_character_, neg_log10_p = NA_real_,
    status = status, source_url = if (is.null(variant)) NA_character_ else phewasUrl(provider, variant))
}

phewasAudit <- function(rows, problem) {
  present <- !is.na(rows$phenotype_id)
  n_results <- sum(rows$status == "reported")
  status <- if (any(present)) {
    if (any(rows$status == "p_unavailable")) "partial_p_values" else "phenotypes_returned"
  } else rows$status[1L]
  data.frame(input_rsid = rows$input_rsid[1L], rsid = rows$rsid[1L], cohort = rows$cohort[1L],
             assembly = rows$assembly[1L], variant = rows$variant[1L], status = status,
             phenotypes = sum(present), reported = n_results,
             p_unavailable = sum(rows$status == "p_unavailable"),
             p_underflow = sum(rows$status == "p_underflow"),
             source_flagged = sum(rows$status == "source_flagged"),
             problem = problem, stringsAsFactors = FALSE)
}
