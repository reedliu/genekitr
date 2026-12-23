#' Export an enrichment run
#'
#' Save results, inputs and settings together for review or to rerun an analysis.
#' @param fit Result from \code{genORA()}, \code{genGSEA()}, \code{compareORA()},
#'   \code{compareGSEA()}, or \code{cellEnrich()}. Pass the original single-run
#'   result with its replay data.
#' @param dir Path to a new directory for the export.
#' @param provenance Optional named list describing input and annotation
#'   sources, species, genome build and release.
#' @param mapping Optional ID mapping table or an audit list. A list may
#'   include \code{mapping} and \code{candidates} tables. By default, an audit
#'   attached to \code{fit} is exported when available.
#'
#' @return Invisibly returns the absolute output directory. The directory contains
#'   tab-separated result tables, the saved run and a manifest. Open \code{results.tsv}
#'   to review pathway statistics.
#' @details The archive contains tabular results and diagnostics, a saved
#'   R object with analysis arguments and annotation, a software manifest,
#'   file checksums and a replay script. The script verifies the archived
#'   files and reruns inference with the installed Genekitr package.
#'   Single-run exports include the effective background or ranking, pathway
#'   membership, ID audit and coverage diagnostics. Replay uses the archived
#'   analysis IDs and GSEA random state, so it does not need to look up IDs or
#'   download gene sets. Use the software versions listed in the manifest
#'   for an exact comparison.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#exportenrich}{Online function guide}
#' @export
#' @examples
#' \dontrun{
#' # fit is returned by genORA(), genGSEA(), compareORA(), compareGSEA() or cellEnrich().
#' exportEnrich(fit, tempfile("enrichment-"))
#' }
exportEnrich <- function(fit, dir, provenance = NULL, mapping = NULL) {
  method <- enrichmentRunMethod(fit)
  single <- method %in% c("genORA", "genGSEA")
  snapshot <- attr(fit, "enrichment_replay", exact = TRUE)
  if (single) validateSingleEnrichmentTable(fit, method, snapshot)
  if (is.null(mapping)) {
    mapping <- switch(method, genORA = attr(fit, "id_mapping", exact = TRUE),
                      genGSEA = fit$id_mapping, fit$mapping)
  }
  if (!is.character(dir) || length(dir) != 1L || is.na(dir) ||
      !nzchar(dir) || file.exists(dir) || dir.exists(dir)) {
    stop("Supply a new directory for the export.", call. = FALSE)
  }
  if (!is.null(provenance) && (!is.list(provenance) || is.null(names(provenance)))) {
    stop("'provenance' must be a named list.", call. = FALSE)
  }
  if (!is.null(mapping) && !is.list(mapping)) {
    stop("'mapping' must be an audit list or a data frame.", call. = FALSE)
  }
  parent <- dirname(dir)
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE)
  parent <- normalizePath(parent, mustWork = TRUE)
  target <- file.path(parent, basename(dir))
  stage <- tempfile(pattern = ".enrichment-", tmpdir = parent)
  if (!dir.create(stage)) stop("Cannot create an export directory.", call. = FALSE)
  on.exit(unlink(stage, recursive = TRUE))
  write <- function(table, file) {
    utils::write.table(table, file.path(stage, file), sep = "\t", row.names = FALSE,
                       quote = TRUE, qmethod = "double", na = "", fileEncoding = "UTF-8")
  }
  run <- list(method = method, fit = fit, provenance = provenance, mapping = mapping)
  saveRDS(run, file.path(stage, "analysis.rds"), version = 3)
  if (single) {
    inputs <- snapshot$inputs
    write(if (method == "genORA") fit else fit$gsea_df, "results.tsv")
    write(attr(fit, "enrichment_diagnostics", exact = TRUE), "diagnostics.tsv")
    members <- inputs$pathways
    write(data.frame(term_id = as.character(rep(names(members), lengths(members))),
                     gene_id = as.character(unlist(members, use.names = FALSE))),
          "pathway_membership.tsv")
    if (method == "genORA") {
      write(data.frame(gene_id = inputs$background), "background.tsv")
    } else {
      write(fit$genelist, "ranking.tsv")
    }
    metadata <- attr(fit, "enrichment_provenance", exact = TRUE)
  } else {
    for (table in c("results", "summary", "groups", "comparison", "leading_edge",
                    "contributors", "edge_comparison", "row_audit", "drivers")) {
      if (is.data.frame(fit[[table]])) write(fit[[table]], paste0(table, ".tsv"))
    }
    for (key in c("issues", "input_audit", "background_audit", "term_coverage")) {
      table <- do.call(rbind, Map(function(qc, group) {
        table <- qc[[key]]
        if (is.null(table)) return(NULL)
        data.frame(group = rep(group, nrow(table)), table)
      }, fit$diagnostics, names(fit$diagnostics)))
      if (!is.null(table)) write(table, paste0(key, ".tsv"))
    }
    metadata <- fit$metadata
  }
  if (is.data.frame(mapping)) {
    write(mapping, "mapping.tsv")
  } else {
    for (name in c("mapping", "status", "candidates")) {
      if (is.data.frame(mapping[[name]])) write(mapping[[name]], paste0("id-", name, ".tsv"))
    }
  }
  manifest <- c(list(method = method, genekitr = as.character(utils::packageVersion("genekitr")),
                     r = as.character(getRversion()), provenance = provenance,
                     analysis = metadata))
  dput(manifest, file.path(stage, "manifest.R"))
  writeLines(c(
    'arg <- grep("^--file=", commandArgs(), value = TRUE)',
    'stopifnot(length(arg) == 1L)',
    'folder <- dirname(normalizePath(sub("^--file=", "", arg)))',
    'checks <- read.delim(file.path(folder, "checksums.tsv"), colClasses = "character")',
    'stopifnot(identical(basename(checks$file), checks$file))',
    'actual <- unname(tools::md5sum(file.path(folder, checks$file)))',
    'stopifnot(identical(actual, checks$md5))',
    'run <- readRDS(file.path(folder, "analysis.rds"))',
    if (single) 'genekitr:::replaySingleEnrichment(run$fit, run$method)' else c(
      'func <- switch(run$method, ORA = genekitr::compareORA, GSEA = genekitr::compareGSEA)',
      'replayed <- do.call(func, run$fit$inputs)',
      'genes <- if (run$method == "ORA") "contributors" else "leading_edge"',
      'for (table in c("results", genes)) stopifnot(identical(replayed[[table]], run$fit[[table]]))'
    ),
    'message("Verified replay of term statistics and contributing genes.")'
  ), file.path(stage, "replay.R"))
  files <- list.files(stage)
  write(data.frame(file = files, md5 = unname(tools::md5sum(file.path(stage, files)))),
        "checksums.tsv")
  if (file.exists(target) || !file.rename(stage, target)) {
    stop("Could not move the completed export into 'dir'.", call. = FALSE)
  }
  invisible(target)
}

enrichmentRunMethod <- function(fit) {
  snapshot <- attr(fit, "enrichment_replay", exact = TRUE)
  if (is.list(snapshot)) {
    if (identical(snapshot$method, "genORA") && is.data.frame(fit)) return("genORA")
    if (identical(snapshot$method, "genGSEA") && is.data.frame(fit$gsea_df)) return("genGSEA")
  }
  if (!is.list(fit) || !is.list(fit$inputs) || !is.data.frame(fit$results) ||
      !all(c("group", "term_id", "status", "p_adjust", "significant") %in% names(fit$results))) {
    stop("Supply a result from genORA(), genGSEA(), compareORA(), compareGSEA() or cellEnrich().",
         call. = FALSE)
  }
  if (is.data.frame(fit$contributors) && "gene_lists" %in% names(fit$inputs)) return("ORA")
  if (is.data.frame(fit$leading_edge) && "rankings" %in% names(fit$inputs)) return("GSEA")
  stop("Supply a result from compareORA() or compareGSEA().", call. = FALSE)
}

#' @rdname exportEnrich
#' @export
exportEnrichment <- exportEnrich
