#' Import a ShinyGO enrichment report
#'
#' Read a ShinyGO enrichment export for plotting in Genekitr.
#' @param shinygo_file ShinyGO result file.
#'
#' @importFrom dplyr select mutate relocate
#' @importFrom stats setNames
#' @importFrom rlang .data
#' @return A data frame with one row per pathway. \code{Count} is the number of matching
#'   genes, \code{FoldEnrich} is the reported fold enrichment and \code{qvalue} is the
#'   reported FDR. Pass the table to \code{plotEnrich()}.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#importshinygo}{Online function guide}
#' @export
#' @examples
#' \dontrun{
#' x <- importShinyGO("shinygo_results.csv")
#' plotEnrich(x, plot_type = "dot", stats_metric = "qvalue")
#' }

importShinyGO <- function(shinygo_file) {
  if (!requireNamespace("rio", quietly = TRUE)) {
    stop("Package \"rio\" needed for this function to work.
         Please install it by install.packages('rio')",call. = FALSE)
  }

  shinygo <- rio::import(shinygo_file)

  dat <- shinygo %>%
    dplyr::select(c('Ontology Code','Pathway','nGenes','Pathway Genes','Enrichment FDR','Genes','Fold Enrichment')) %>%
    stats::setNames(c('ID','Description','Count','Pathway_count','qvalue','geneID','FoldEnrich')) %>%
    dplyr::mutate(RichFactor = Count/Pathway_count) %>%
    dplyr::relocate(RichFactor,.after = FoldEnrich) %>%
    dplyr::relocate(Count,.after = geneID) %>%
    dplyr::select(-Pathway_count) %>%
    dplyr::mutate(geneID = gsub('\\s+','/',geneID) ) %>%
    dplyr::mutate(FoldEnrich = as.numeric(FoldEnrich)) %>%
    dplyr::mutate(qvalue = as.numeric(qvalue))

  return(dat)
}

utils::globalVariables(c(
  "Pathway_count", "RichFactor"
))

#' @rdname importShinyGO
#' @export
importShinygo <- importShinyGO
