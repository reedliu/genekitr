#' Reduce redundancy in GO results
#'
#' Group related GO terms by semantic similarity to make a long enrichment table easier
#' to read.
#' @param enrich_df GO enrichment analysis of \code{genORA()} result.
#' @param sim_method GO semantic similarity method. Choose "Resnik", "Lin",
#'   "Rel", "Jiang" or "Wang".
#' @param org  Organism name from \code{biocOrg_name}.
#' @param ont  One of "bp", "mf", and "cc".
#'
#' @importFrom dplyr arrange distinct pull
#'
#' @return A data frame of representative GO terms and their enrichment statistics. Use
#'   it for a shorter table or plot.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#simplifygo}{Online function guide}
#' @export
#'
#' @examples
#' \dontrun{
#' # ego is a GO enrichment table from genORA().
#' plotEnrich(simplifyGO(ego, org = "human", ont = "bp"), plot_type = "bar")
#' }
simplifyGO <- function(enrich_df,
                  sim_method = c("Resnik", "Lin", "Rel", "Jiang", "Wang"),
                  org = NULL,
                  ont = NULL) {
  sim_method <- match.arg(sim_method)

  simterm <- get_sim_data(enrich_df,
    sim_method = sim_method,
    org = org, ont = ont
  ) %>%
    .[["r"]] %>%
    dplyr::arrange(cluster) %>%
    dplyr::distinct(parent, .keep_all = TRUE) %>%
    dplyr::pull(go)

  egosim <- enrich_df %>% dplyr::filter(.[[1]] %in% simterm)


  return(egosim)
}

#' @rdname simplifyGO
#' @export
simGO <- simplifyGO
