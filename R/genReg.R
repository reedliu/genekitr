#' Check upstream regulation against perturbation data
#'
#' Find curated human regulators in CollecTRI and check whether perturbing
#' them changed the target's expression in GPSAdb.
#'
#' @param id Human gene symbols. Supply one symbol or a character vector.
#' @param cell Optional cell-line names from GPSAdb. Matching ignores
#'   case and spaces.
#' @param output Use \code{"simple"} for one row per gene and regulator,
#'   or \code{"full"} for one row per matching perturbation experiment.
#' @param padj Adjusted P value cutoff for the differential expression results. Defaults to
#'   0.05 and includes values strictly below the cutoff.
#'
#' @return A data frame. The simple table gives the curated direction,
#'   the number of contrasts with a tested expression result, and counts of
#'   supporting, opposing and other responses. The full table adds the cell
#'   line, tissue, regulator Ensembl ID, perturbation method, sample counts, log2 fold change,
#'   adjusted P value, GPSAdb dataset ID and original study accession.
#' @details Genekitr reads a local release that combines CollecTRI
#'   with differential expression recalculated from GPSAdb counts using edgeR.
#'   The bundled preview covers three contrasts. Set the R option
#'   \code{genekitr.reg_reference} to a local file to use another Genekitr
#'   regulation release. The \code{provenance} attribute records coverage
#'   and the model used.
#'
#'   Lower expression after knockdown, knockout or CRISPRi supports a
#'   curated activator. Higher expression supports a curated repressor.
#'   Other methods and conflicting curated signs are counted as \code{other}.
#'   If \code{tested} is zero, the response counts are \code{NA}.
#'   A zero response count with \code{tested} above zero means that no
#'   response passed the cutoff for that category. Different contrasts
#'   can share samples or a study.
#' @seealso \code{\link{genExpr}()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#genreg}{Online function guide}
#' @export
#' @examples
#' \donttest{
#' head(genReg("CDKN1A"))
#' x <- genReg("CDKN1A", cell = "iPSCs", output = "full")
#' subset(x, dataset == "D26005")
#' }
genReg <- function(id, cell = NULL, output = c("simple", "full"), padj = 0.05) {
  output <- match.arg(output)
  if (!is.character(id) || !is.null(dim(id)) || !length(id) || anyNA(id)) {
    stop("Supply one or more human gene symbols.", call. = FALSE)
  }
  genes <- unique(toupper(trimws(id)))
  if (any(!grepl("^[A-Z0-9][A-Z0-9._-]{0,59}$", genes) | !grepl("[A-Z]", genes)) ||
      any(grepl("^ENS[A-Z]*G[0-9]+([.][0-9]+)?$", genes))) {
    stop("Use human gene symbols such as 'CDKN1A'.", call. = FALSE)
  }
  if (!is.null(cell) && (!is.character(cell) || !is.null(dim(cell)) ||
      anyNA(cell) || any(!nzchar(trimws(cell))))) {
    stop("Supply GPSAdb cell-line names such as 'HCT 116'.", call. = FALSE)
  }
  if (!is.numeric(padj) || is.complex(padj) || length(padj) != 1L ||
      !is.finite(padj) || padj <= 0 || padj > 1) {
    stop("'padj' must be a number greater than 0 and at most 1.", call. = FALSE)
  }

  reference <- regReference()
  candidates <- reference$edges[reference$edges$gene %in% genes, , drop = FALSE]
  missing <- setdiff(genes, candidates$gene)
  if (length(missing)) {
    message("No curated regulators in this release for ", toString(missing), ".")
  }
  if (isTRUE(reference$provenance$preview)) {
    message("Genekitr regulation preview. ", reference$provenance$modeled, " modeled GPSAdb datasets.")
  }

  studies <- reference$experiments[reference$experiments$status == "modeled", , drop = FALSE]
  if (length(cell)) {
    cell_key <- function(label) gsub("[[:space:]]+", "", toupper(label))
    studies <- studies[cell_key(studies$cell) %in% cell_key(cell), , drop = FALSE]
  }
  effects <- reference$effects
  effects <- effects[effects$gene %in% genes & effects$dataset %in% studies$dataset, , drop = FALSE]
  tested <- dplyr::inner_join(effects, studies, by = "dataset", relationship = "many-to-one")
  tested <- dplyr::inner_join(tested, candidates, by = c("gene", "regulator"),
                             relationship = "many-to-one")
  full <- tested[!is.na(tested$padj) & tested$padj < padj, , drop = FALSE]
  loss <- full$perturbation %in% c("Knock_down", "Knock_out", "CRISPRi")
  expected <- unname(c(activation = -1L, repression = 1L)[full$collectri])
  agrees <- sign(full$log2fc) == expected
  full$evidence <- dplyr::case_when(
    !loss | is.na(expected) | full$log2fc == 0 ~ "other",
    agrees ~ "supporting",
    TRUE ~ "opposing"
  )

  if (output == "full") {
    result <- full[order(match(full$gene, genes), full$regulator, full$padj, full$dataset),
                   c("gene", "regulator", "regulator_ensembl", "collectri", "evidence", "cell", "tissue",
                     "method", "n_samples", "n_control", "n_treated", "log2fc", "padj",
                     "dataset", "accession", "accession_url"), drop = FALSE]
  } else {
    denominator <- dplyr::summarise(tested, tested = sum(!is.na(.data$padj)),
                                    .by = c("gene", "regulator"))
    counts <- dplyr::summarise(full, supporting = sum(.data$evidence == "supporting"),
                               opposing = sum(.data$evidence == "opposing"),
                               other = sum(.data$evidence == "other"),
                               .by = c("gene", "regulator"))
    result <- dplyr::left_join(candidates, denominator, by = c("gene", "regulator"))
    result <- dplyr::left_join(result, counts, by = c("gene", "regulator"))
    result$tested[is.na(result$tested)] <- 0L
    for (column in c("supporting", "opposing", "other")) {
      result[[column]][result$tested > 0L & is.na(result[[column]])] <- 0L
    }
    result <- result[order(match(result$gene, genes), -result$supporting,
                           result$opposing, -result$tested, result$regulator), , drop = FALSE]
  }
  rownames(result) <- NULL
  attr(result, "provenance") <- c(reference$provenance, list(padj = padj, cell = cell))
  result
}

regReference <- function() {
  path <- getOption("genekitr.reg_reference",
                    system.file("extdata", "regulation", "reference.rds", package = "genekitr"))
  if (!is.character(path) || length(path) != 1L || is.na(path) || !file.exists(path)) {
    stop("Set 'genekitr.reg_reference' to the path of a Genekitr regulation reference.",
         call. = FALSE)
  }
  reference <- readRDS(path)
  if (!is.list(reference) || !identical(reference$provenance$schema, 1L) ||
      !all(vapply(reference[c("edges", "experiments", "effects")], is.data.frame, logical(1L)))) {
    stop("Unsupported Genekitr regulation reference.", call. = FALSE)
  }
  reference
}
