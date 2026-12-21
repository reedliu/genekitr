#' Find cancer study codes and mouse tumor models
#'
#' @param query Optional cancer name, text fragment, study code or ID.
#' @param source Use \code{"tcga"} for TCGA cancer codes or \code{"cptac"} for
#'   the sample-level protein cohorts supported by \code{genProt()}.
#'   Use \code{"mouse_tumor"} for the models accepted by mouse \code{genExpr()}.
#' @return A data frame with \code{study} for use in the analysis function,
#'   and the study or model name. The CPTAC table also provides cBioPortal
#'   study IDs. The mouse catalog reads the header of the expression atlas
#'   and caches that atlas on first use.
#' @details TCGA codes describe the disease catalog. Sample and assay coverage
#'   depends on the dataset selected by the analysis.
#'   For example, \code{listStudies("lung")} returns LUAD and LUSC. Pass the
#'   code or full cancer name for the desired cohort to \code{study}.
#' @seealso \code{\link{listBiosamples}()}, \code{\link{genExpr}()}, \code{\link{genProt}()}\cr
#'   \href{https://reedliu.github.io/genekitr/expression.html#liststudies}{Online function guide}
#' @examples
#' listStudies("lung")
#' listStudies(source = "cptac")
#' \dontrun{
#' listStudies(source = "mouse_tumor")
#' }
#' @export
listStudies <- function(query = NULL, source = c("tcga", "cptac", "mouse_tumor")) {
  source <- match.arg(source)
  if (source == "mouse_tumor") {
    models <- exprMouseTumorModels(names(exprBiosampleHeader("mouse_tumor", "\t")))
    codes <- sort(unique(models))
    catalog <- data.frame(study = codes, name = codes)
  } else {
    codes <- if (source == "tcga") names(exprToilDiseases) else names(protCptacStudies)
    catalog <- data.frame(study = codes, name = unname(exprToilDiseases[codes]))
    if (source == "cptac") catalog$study_id <- unname(protCptacStudies)
  }
  if (is.null(query)) return(catalog)
  query <- disInput(query, "query")
  keys <- biosampleKey(do.call(paste, catalog))
  keep <- Reduce("|", lapply(biosampleKey(query), grepl, x = keys, fixed = TRUE))
  if (!any(keep)) {
    suggestions <- unique(unlist(lapply(query, function(one) {
      c(choiceTitleSuggestions(one, catalog$name),
        biosampleSuggestions(biosampleKey(one), catalog$study, biosampleKey(catalog$study)))
    })))
    message("No study names matched.", choiceExamples(suggestions), " Run listStudies(source = '", source,
            "') for the full catalog.")
  }
  catalog[keep, , drop = FALSE]
}

tcgaStudyId <- function(code) paste0(tolower(code), "_tcga_pan_can_atlas_2018")

studyCodes <- function(study, source = "tcga") {
  candidates <- listStudies(source = source)
  guide <- paste0("listStudies(source = '", source, "')")
  study <- disInput(study, "study")
  resolved <- vapply(study, function(value) {
    # Study accessions are preserved for functions that already accept them.
    if (source == "tcga" && isExprPortalStudy(tolower(value))) return(tolower(value))
    if (source == "tcga" && grepl("[/\\\\]", value)) {
      stop("Supply a TCGA cancer name, code or PanCancer Atlas study ID. Run listStudies().", call. = FALSE)
    }
    if (source == "cptac" && tolower(value) == "normal") return("normal")
    aliases <- if (source == "cptac") stats::setNames(candidates$name, biosampleKey(candidates$study_id))
    name <- biosampleMatch(value, candidates$name, "Study", guide, ids = candidates$study,
                           aliases = aliases)
    candidates$study[match(name, candidates$name)]
  }, character(1), USE.NAMES = FALSE)
  unique(resolved)
}

choiceExamples <- function(values, limit = 5L) {
  values <- unique(values[!is.na(values) & nzchar(values)])
  if (!length(values)) return("")
  shown <- utils::head(values, limit)
  paste0(" Choices include ", paste(sQuote(shown), collapse = ", "), ".")
}

choiceTitleSuggestions <- function(query, labels) {
  labels <- unique(labels[!is.na(labels) & nzchar(labels)])
  key <- biosampleKey(query)
  if (nchar(key) < 5L || !length(labels)) return(character())
  distance <- as.numeric(utils::adist(key, biosampleKey(labels), partial = TRUE))
  indices <- order(distance, labels)
  labels[utils::head(indices[distance[indices] <= min(2L, nchar(key) %/% 5L)], 5L)]
}
