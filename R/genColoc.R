#' Look up genetic signals shared by GWAS and molecular QTLs
#'
#' @param variant One human rsID or GRCh38 SNV such as \code{"11:61802358:C:T"}.
#' @param study Optional GWAS study ID or phenotype text, such as
#'   \code{"GCST90301960"} or \code{"cholelithiasis"}. Use
#'   \code{output = "choices"} to find study IDs for the input variant.
#' @param tissue Optional tissue or cell type name. Matching is case-insensitive.
#' @param qtl One or more of \code{"eqtl"}, \code{"sqtl"}, \code{"pqtl"},
#'   \code{"sceqtl"}, or \code{"scsqtl"}.
#' @param n Maximum number of GWAS credible sets, ordered by GWAS P value.
#'   Use \code{Inf} to retrieve every matching set.
#' @param output Use \code{"simple"} for candidate genes and their results or
#'   \code{"full"} for study and credible set identifiers, lead variants and links,
#'   or \code{"choices"} to list candidate GWAS studies before querying QTLs.
#' @return \code{output = "choices"} returns GWAS study IDs, phenotypes and
#'   credible set IDs for the variant, subject to the study search and \code{n}.
#'   Other outputs return a data frame with one row per reported GWAS and molecular QTL
#'   credible-set pair. Its \code{queries} attribute records the GWAS sets
#'   found, queried, and pair counts or missing results. The \code{provenance}
#'   attribute records the Open Targets release.
#' @details Open Targets reports COLOC-PIP H3 and H4 and/or eCAVIAR CLPP for
#'   overlapping credible sets. Read the two methods' statistics on their own
#'   scales. H4 concerns a shared genetic signal under this model. Test
#'   mediation using additional data. The query variant can be any member of
#'   the GWAS credible set. \code{shared_variants} counts overlapping members.
#' @seealso \code{\link{genQtl}()}, \code{\link{genPhewas}()}, \code{\link{genGwas}()}\cr
#'   \href{https://reedliu.github.io/genekitr/variants.html#gencoloc}{Online function guide}
#' @examples
#' \dontrun{
#' genColoc("rs174546", study = "GCST90301960", output = "choices")
#' x <- genColoc("rs174546", study = "GCST90301960", tissue = "liver",
#'               qtl = "eqtl", output = "full")
#' attr(x, "queries")
#' }
#' @export
genColoc <- function(variant, study = NULL, tissue = NULL,
                     qtl = c("eqtl", "sqtl", "pqtl"), n = 5L,
                     output = c("simple", "full", "choices")) {
  variant <- disInput(variant, "variant")
  if (length(variant) != 1L) stop("Supply one rsID or GRCh38 variant.", call. = FALSE)
  if (!is.null(study)) study <- disInput(study, "study")
  if (!is.null(tissue)) tissue <- disInput(tissue, "tissue")
  if (length(study) > 1L || length(tissue) > 1L) {
    stop("Supply one study or phenotype and one tissue per query.", call. = FALSE)
  }
  qtl <- unique(match.arg(tolower(qtl), c("eqtl", "sqtl", "pqtl", "sceqtl", "scsqtl"),
                          several.ok = TRUE))
  if (!is.numeric(n) || length(n) != 1L || is.na(n) || n < 1 || n != floor(n)) {
    stop("'n' must be a positive whole number or Inf.", call. = FALSE)
  }
  output <- match.arg(output)
  client <- otClient()
  keys <- colocVariantKeys(variant)
  results <- list()
  catalog <- list()
  queries <- list()
  study_search <- if (!is.null(study)) {
    paste0(",search:{text:", otQuote(study), ",fields:[STUDY_ID,TRAIT_FROM_SOURCE]}")
  }
  tissue_search <- if (!is.null(tissue)) {
    paste0(",search:{text:", otQuote(tissue), ",fields:[BIOSAMPLE_NAME]}")
  }
  for (key in keys) {
    sets <- otPages(function(index, size) {
      query <- sprintf(paste0("variant(variantId:%s) { variantId credibleSetsView(studyTypes:[gwas],",
                              "sort:[{key:P_VALUE,direction:ASCENDING}],page:{index:%d,size:%d}%s) {",
                              "count rows { credibleSetId studyId traitFromSource leadVariantId ",
                              "fineMappingMethod confidence posteriorProbability } } }"),
                       otQuote(key), index, size, study_search %||% "")
      found <- client(query)$variant
      if (!is.null(found) && found$variantId != key) {
        stop("Open Targets returned a different variant.", call. = FALSE)
      }
      found$credibleSetsView
    }, n)
    audit <- data.frame(variant = key, gwas_sets = sets$count, queried = length(sets$rows),
                        pairs = 0L, status = "reported")
    if (!sets$found) audit$status <- "variant_not_found"
    if (sets$found && sets$count == 0L) audit$status <- "no_matching_gwas_set"
    if (output == "choices") {
      catalog <- c(catalog, lapply(sets$rows, colocStudyChoice, key = key))
      queries[[length(queries) + 1L]] <- audit
      next
    }
    for (gwas in sets$rows) {
      result <- otPages(function(index, size) {
        query <- sprintf(paste0("credibleSet(credibleSetId:%s) { credibleSetId ",
                                "colocalisationView(studyTypes:[%s],page:{index:%d,size:%d}%s){",
                                "count rows { otherCredibleSetId studyId targetId targetApprovedSymbol ",
                                "biosampleId biosampleName condition projectId studyType leadVariantId ",
                                "colocalisationMethod numberColocalisingVariants h3 h4 clpp } } }"),
                         otQuote(gwas$credibleSetId), paste(qtl, collapse = ","),
                         index, size, tissue_search %||% "")
        found <- client(query)$credibleSet
        if (is.null(found) || found$credibleSetId != gwas$credibleSetId) {
          stop("Open Targets did not return the requested GWAS credible set.", call. = FALSE)
        }
        found$colocalisationView
      })
      results <- c(results, lapply(result$rows, colocRow, key = key, gwas = gwas))
      audit$pairs <- audit$pairs + length(result$rows)
    }
    if (audit$queried > 0L && audit$pairs == 0L) audit$status <- "no_reported_colocalisation"
    queries[[length(queries) + 1L]] <- audit
  }
  if (!length(keys)) {
    queries[[1L]] <- data.frame(variant = NA_character_, gwas_sets = 0L, queried = 0L,
                                pairs = 0L, status = "no_grch38_snv")
  }
  rows <- unique(dplyr::bind_rows(c(list(colocRow()[0, ]), results)))
  if (output == "choices") rows <- unique(dplyr::bind_rows(c(list(colocStudyChoice()[0, ]), catalog)))
  if (output == "simple") {
    rows <- rows[c("gene", "tissue", "qtl", "phenotype", "gwas_study", "h4", "clpp", "shared_variants")]
  }
  attr(rows, "queries") <- dplyr::bind_rows(queries)
  if (output != "choices" && !nrow(rows) && length(keys) && (!is.null(study) || !is.null(tissue))) {
    message("No colocalisation pairs for this selection. Use genColoc(variant, output = 'choices') for GWAS studies, ",
            "or omit tissue to see biosamples in the results.")
  }
  attr(rows, "provenance") <- c(client(), list(assembly = "GRCh38", study = study,
                                              tissue = tissue, qtl = qtl, n = n))
  rows
}

colocStudyChoice <- function(gwas = list(), key = NA_character_) {
  data.frame(variant = key, study = otTake(gwas, "studyId"), phenotype = otTake(gwas, "traitFromSource"),
             credible_set = otTake(gwas, "credibleSetId"))
}

colocVariantKeys <- function(variant) {
  if (isSnpId(tolower(variant))) {
    resolved <- phewasRefSnp(tolower(variant))
    if (!NROW(resolved$variants)) return(character())
    return(gsub(":", "_", resolved$variants$key[resolved$variants$assembly == "GRCh38"], fixed = TRUE))
  }
  key <- sub("^CHR", "", toupper(variant))
  pattern <- "^([1-9]|1[0-9]|2[0-2]|X|Y)[:_-]([1-9][0-9]*)[:_-]([ACGT])[:_-]([ACGT])$"
  if (!grepl(pattern, key) || substr(key, nchar(key), nchar(key)) == substr(key, nchar(key) - 2, nchar(key) - 2)) {
    stop("Use a human rsID or a GRCh38 SNV such as '11:61802358:C:T'.", call. = FALSE)
  }
  sub(pattern, "\\1_\\2_\\3_\\4", key)
}

colocRow <- function(row = list(), key = NA_character_, gwas = list()) {
  method <- otTake(row, "colocalisationMethod")
  coloc <- grepl("COLOC", method, ignore.case = TRUE)
  ecaviar <- grepl("ECAVIAR", method, ignore.case = TRUE)
  gwas_set <- otTake(gwas, "credibleSetId")
  qtl_set <- otTake(row, "otherCredibleSetId")
  number <- function(x, field) otTake(x, field, NA_real_)
  data.frame(gene = otTake(row, "targetApprovedSymbol"), ensembl = otTake(row, "targetId"),
             tissue = otTake(row, "biosampleName"), biosample_id = otTake(row, "biosampleId"),
             condition = otTake(row, "condition"), qtl = otTake(row, "studyType"),
             qtl_project = otTake(row, "projectId"), qtl_study = otTake(row, "studyId"),
             phenotype = otTake(gwas, "traitFromSource"), gwas_study = otTake(gwas, "studyId"),
             method = method, h3 = if (coloc) number(row, "h3") else NA_real_,
             h4 = if (coloc) number(row, "h4") else NA_real_,
             clpp = if (ecaviar) number(row, "clpp") else NA_real_,
             shared_variants = number(row, "numberColocalisingVariants"),
             query_variant = key, query_pip = number(gwas, "posteriorProbability"),
             gwas_lead = otTake(gwas, "leadVariantId"), qtl_lead = otTake(row, "leadVariantId"),
             gwas_fine_mapping = otTake(gwas, "fineMappingMethod"),
             gwas_confidence = number(gwas, "confidence"), gwas_set = gwas_set, qtl_set = qtl_set,
             gwas_url = ifelse(is.na(gwas_set), NA_character_, paste0("https://platform.opentargets.org/credible-set/", gwas_set)),
             qtl_url = ifelse(is.na(qtl_set), NA_character_, paste0("https://platform.opentargets.org/credible-set/", qtl_set)))
}
