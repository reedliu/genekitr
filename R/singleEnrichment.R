enrichmentDiagnosticsRow <- function(group, status, ids, annotated, eligible,
                                     used, background, tested, pass_p, reported) {
  data.frame(group = group, status = status, input_rows = length(ids),
             mapped_rows = sum(!is.na(ids)), annotated_rows = annotated,
             used_genes = used, background_genes = background,
             size_eligible_sets = eligible, tested_sets = tested,
             passed_p = pass_p, reported_sets = reported)
}

stopEmptyEnrichment <- function(diagnostics) {
  reason <- c(
    no_groups = "No input rows have a group label. Check 'group_list'.",
    no_ids_in_background = "No selected IDs are in the effective background. Check the species, ID type and background.",
    no_ids_in_gene_sets = "No ranking IDs match the gene sets. Check the species and gene ID type.",
    constant_ranking = "The ranking needs at least two distinct scores. Check the statistic used to rank genes.",
    no_size_eligible_sets = "No gene sets meet the size limits after restricting membership to the background or ranking.",
    no_eligible_term_overlap = "Selected IDs overlap no size-eligible gene sets.",
    no_finite_estimates = "The GSEA engine did not estimate a finite P value and NES for any pathway.",
    p_filtered = "Pathways were tested but none passed the P-value cutoff.",
    q_filtered = "Pathways passed P-value filtering but none passed the q-value filter."
  )
  detail <- reason[unique(diagnostics$status)]
  message <- paste("No terms enriched.", paste(detail, collapse = " "))
  stop(errorCondition(message, class = "genekitr_empty_enrichment",
                      diagnostics = diagnostics))
}

runORAGroups <- function(groups, ...) lapply(groups, runORA, ...)

oraSingleTable <- function(runs, grouped) {
  if (!grouped) return(runs[[1L]]$table)
  dplyr::bind_rows(Map(function(run, label) {
    result <- run$table
    result$Cluster <- rep(label, nrow(result))
    dplyr::relocate(result, Cluster, .after = ID)
  }, runs, names(runs)))
}

enrichmentRandomState <- function() {
  list(kind = RNGkind(), seed = get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
}

restoreEnrichmentRandomState <- function(state) {
  if (!identical(RNGkind(), state$kind)) do.call(RNGkind, as.list(state$kind))
  if (!is.null(state$seed)) {
    assign(".Random.seed", state$seed, envir = .GlobalEnv)
  } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
    rm(".Random.seed", envir = .GlobalEnv)
  }
}

runSingleGSEA <- function(pathways, ranks, term_names, padj_method, p_cutoff, q_cutoff,
                          min_size, max_size, eps, exponent, random_state) {
  if (is.null(random_state)) {
    fit <- data.frame(pathway = character(), ES = numeric(), NES = numeric(),
                      pval = numeric(), padj = numeric(), size = integer(),
                      leadingEdge = I(list()))
  } else {
    restoreEnrichmentRandomState(random_state)
    fit <- as.data.frame(fgsea::fgseaMultilevel(pathways, ranks, minSize = min_size,
                                              maxSize = max_size, eps = eps, gseaParam = exponent,
                                              BPPARAM = BiocParallel::SerialParam()))
    fit <- fit[is.finite(fit$pval) & is.finite(fit$NES), , drop = FALSE]
  }
  padj <- if (padj_method == "BH") fit$padj else stats::p.adjust(fit$pval, padj_method)
  pass_p <- fit$pval <= p_cutoff
  q <- if (any(pass_p)) enrichmentQvalues(fit$pval) else rep(NA_real_, nrow(fit))
  keep <- if (is.null(q_cutoff)) which(pass_p) else which(pass_p & !is.na(q) & q < q_cutoff)
  keep <- keep[order(-abs(fit$NES[keep]))]
  statistics <- fit[c("pathway", "ES", "NES", "pval")]
  statistics$padj <- padj
  status <- if (length(keep)) "reported" else if (!nrow(fit)) "no_finite_estimates" else
    if (!any(pass_p)) "p_filtered" else "q_filtered"
  list(table = gseaResultTable(fit[keep, , drop = FALSE], ranks, term_names, q[keep], padj[keep]),
       statistics = statistics, n_pass_p = sum(pass_p), status = status)
}

validateSingleEnrichmentTable <- function(fit, method, snapshot) {
  if (method == "genORA") {
    submitted <- as.list(fit)
    names(submitted)[1L] <- "ID"
    tested <- oraSingleTable(snapshot$expected, snapshot$grouped)
  } else {
    submitted <- as.list(fit$gsea_df)
    tested <- snapshot$expected$table
  }
  if (!identical(submitted[names(tested)], as.list(tested))) {
    stop("Use the original analysis result for replay. The reported rows or statistics have changed.",
         call. = FALSE)
  }
}

replaySingleEnrichment <- function(fit, method) {
  snapshot <- attr(fit, "enrichment_replay", exact = TRUE)
  validateSingleEnrichmentTable(fit, method, snapshot)
  engine <- switch(method, genORA = runORAGroups, genGSEA = runSingleGSEA)
  state <- enrichmentRandomState()
  on.exit(restoreEnrichmentRandomState(state))
  replayed <- do.call(engine, snapshot$inputs)
  stopifnot(identical(replayed, snapshot$expected))
  invisible(replayed)
}
