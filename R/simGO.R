#' Reduce redundancy in GO results
#'
#' Choose representative GO terms within each ontology and Cluster.
#' @param enrich_df A GO enrichment table with ID (or GO IDs in column one)
#'   and qvalue or p.adjust.
#' @param sim_method Resnik (default), Lin, Rel, Jiang or Wang.
#' @param org Organism such as "human", "Hs", "mouse" or "Mm". Inferred from
#'   Genekitr metadata when available. Wang does not need an organism.
#' @param ont Optional ontology check, "BP", "MF" or "CC". Inferred from GO.db.
#' @param threshold Minimum pairwise similarity in a cluster (0 to 1).
#'   The default 0.3 corresponds to the historical complete-linkage distance 0.7.
#'   A higher threshold retains more detail.
#' @return A subset in input order. Inspect \code{attr(x, "go_map")} for each
#'   original row, representative ID, similarity and status. Annotation versions
#'   and settings are in \code{attr(x, "go_settings")}.
#' @details Install GO.db, DBI and RSQLite. Information-content methods also
#'   need the matching Bioconductor organism database. Counts include direct
#'   annotation records and records for distinct descendants. Resnik and Jiang
#'   use the maximum finite information content to normalize the score.
#'   Wang uses maximum path contributions (is-a 0.8, part-of 0.6, other 0.7).
#'   For a species without an organism database, build a GO collection with
#'   \code{geneset::buildGOSets()}, set \code{go$type <- "custom"} to preserve the
#'   supplied IDs, and run \code{\link{genORA}()}. Then apply Wang to the result.
#'   \href{https://reedliu.github.io/geneset/enrichment.html#custom-go}{Custom GO annotation example}.
#'   Similarities are rounded to three decimal places before complete linkage.
#'   Large Resnik groups can be partitioned by qualifying shared ancestors
#'   before clustering. Dense components still require quadratic memory.
#'   Representatives use the lowest qvalue (p.adjust for missing values), then
#'   lower total similarity to other cluster members, then later input order.
#'   Unknown IDs and terms without information are retained separately.
#'   The annotation snapshot and multi-parent path handling can change groups
#'   relative to earlier versions. Memory grows quadratically within each block.
#' @seealso \code{\link{simplifyEnrich}} for ORA and GSEA grouping,
#'   \code{\link{viewGO}} for tracing original GO terms.
#'   \href{https://reedliu.github.io/genekitr/reference.html#simplifygo}{Online function guide}
#' @export
#' @examples
#' \dontrun{
#' short <- simplifyGO(ego, org = "human")
#' attr(short, "go_map")
#' plotEnrich(short, plot_type = "bar")
#' }
simplifyGO <- function(enrich_df,
                       sim_method = c("Resnik", "Lin", "Rel", "Jiang", "Wang"),
                       org = NULL, ont = NULL, threshold = 0.3) {
  method <- match.arg(sim_method)
  if(!is.numeric(threshold) || length(threshold)!=1L || !is.finite(threshold) ||
     threshold<0 || threshold>1) stop("Use one threshold between 0 and 1.")
  x <- enrich_df
  if(is.data.frame(x) && !nrow(x)) return(x)
  z <- goInput(x,ont)
  score <- goScores(x)
  group <- if("Cluster" %in% names(x)) as.character(x[["Cluster"]]) else rep("all",nrow(x))
  if(anyNA(group)) stop("Missing Cluster labels.")
  if(anyDuplicated(data.frame(group,id=z$id))) stop("Use unique GO IDs within each Cluster.")
  pkg <- if(method!="Wang" && any(!is.na(z$ont))) goOrg(org,x)
  version <- NULL
  map <- data.frame(row=seq_len(nrow(x)),Cluster=group,ontology=z$ont,
                    go=z$id,parent=z$id,similarity=NA_real_,status="unknown")
  for(i in split(map$row,list(group,z$ont),drop=TRUE)) {
    part <- goBlock(z$id[i],score[i],z$ont[i[1L]],method,pkg,threshold)
    version <- part$version
    map[i,c("parent","similarity","status")] <- part$r[c("parent","similarity","status")]
  }
  n <- sum(map$status %in% c("unknown","no_information"))
  if(n) warning(n," GO terms could not be scored and were retained. Inspect attr(result, 'go_map').",call.=FALSE)
  out <- x[map$go==map$parent,,drop=FALSE]
  attr(out,"go_map") <- map
  attr(out,"go_settings") <- list(method=method,threshold=threshold,GO.db=.goIndex$source$version,
                                 organism_db=pkg,organism_version=version)
  out
}

#' @rdname simplifyGO
#' @export
simGO <- simplifyGO
