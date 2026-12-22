# NCBI gene_summary.gz, 2026-12-15. Resolve by organism and Gene ID only.
allianceDescriptions <- local({
  index <- NULL
  function(org) {
    if (is.null(index)) {
      path <- system.file("extdata", "alliance.tsv.xz", package = "genekitr", mustWork = TRUE)
      tab <- utils::read.delim(path, colClasses = "character", quote = "", fileEncoding = "UTF-8")
      index <<- split(stats::setNames(tab$summary, tab$entrezid), tab$taxid)
    }
    index[[switch(org, hsapiens = "9606", mmusculus = "10090")]]
  }
})

fillGeneSummary <- function(summary, ids, org) {
  if (!org %in% c("hsapiens", "mmusculus") || !length(ids)) return(summary)
  missing <- (is.na(summary) | trimws(summary) %in% c("", "-")) & !is.na(ids)
  if (any(missing)) {
    lookup <- allianceDescriptions(org)
    summary[missing] <- lookup[as.character(ids[missing])]
  }
  summary
}
