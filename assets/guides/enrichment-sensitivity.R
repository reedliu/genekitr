# Rscript --vanilla enrichment-sensitivity.R pathway-context-example.rds sensitivity-output
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 2:3 || file.exists(args[2L])) {
  stop("Supply the example RDS, a new output directory and, optionally, one contrast name.",
       call. = FALSE)
}
suppressPackageStartupMessages(library(genekitr))
example <- readRDS(args[1L])
contrast <- if (length(args) == 3L) args[3L] else "mGPC/OPC"
de <- example$de[which(example$de$group == contrast), ]
if (!nrow(de)) stop("Choose a contrast from the example data.", call. = FALSE)
geneset <- example$geneset
tested <- unique(de$gene_id)
hits <- de$gene_id[which(de$log2fc > 0 & de$p_adjust <= 0.05)]
foreground <- stats::setNames(list(hits), contrast)

ora <- lapply(c(annotated = "annotated", supplied = "supplied"), function(background) {
  compareORA(gene_lists = foreground, universe = tested, geneset = geneset,
             ora_background = background, min_gset_size = 10, max_gset_size = 500,
             adjust_scope = "per_group", fdr_cutoff = 0.05)
})

# Use the same eligible gene IDs and the same row order for tied scores.
de$eligible <- is.finite(de$stat) & is.finite(de$log2fc)
de <- de[order(de$gene_id, method = "radix"), ]
rankings <- lapply(c(stat = "stat", log2fc = "log2fc"), function(score) {
  prepareGSEA(de, score_col = score, eligible_col = "eligible", ranked_scope = "all_tested")
})
gsea <- lapply(rankings, function(ranks) {
  compareGSEA(ranks, geneset = geneset, min_gset_size = 10, max_gset_size = 500,
              adjust_scope = "per_group", fdr_cutoff = 0.05, seed = 1L, workers = 1L)
})

term_keys <- c("group", "term_id")
pair_terms <- function(fits) {
  merge(fits[[1L]]$results, fits[[2L]]$results, by = term_keys, all = TRUE,
        suffixes = paste0("_", names(fits)))
}
ora_terms <- pair_terms(ora)
for (setting in names(ora)) {
  table <- ora[[setting]]$results
  eligible <- table$status == "tested" & table$foreground_size > 0 & table$term_size > 0
  fold <- rep(NA_real_, nrow(table))
  fold[eligible] <- with(table[eligible, ],
    (overlap / foreground_size) / (term_size / background_size))
  key <- paste(table$group, table$term_id, sep = "\t")
  rows <- match(paste(ora_terms$group, ora_terms$term_id, sep = "\t"), key)
  ora_terms[[paste0("fold_enrichment_", setting)]] <- fold[rows]
}
gsea_terms <- pair_terms(gsea)
for (setting in names(gsea)) {
  gsea_terms[[paste0("p_rank_", setting)]] <-
    rank(gsea_terms[[paste0("p_adjust_", setting)]], ties.method = "min", na.last = "keep")
}

pair_genes <- function(fits, field, terms) {
  keys <- c(term_keys, "gene_id")
  contributions <- lapply(fits, function(fit) {
    table <- fit[[field]]
    fields <- intersect(c(keys, "rank", "score"), names(table))
    cbind(table[fields], contributes = rep(TRUE, nrow(table)))
  })
  paired <- merge(contributions[[1L]], contributions[[2L]], by = keys, all = TRUE,
                  suffixes = paste0("_", names(fits)))
  state_columns <- paste0("status_", names(fits))
  paired <- merge(paired, terms[c(term_keys, state_columns)], by = term_keys)
  for (setting in names(fits)) {
    value <- paste0("contributes_", setting)
    tested <- paired[[paste0("status_", setting)]] %in% "tested"
    paired[[value]] <- ifelse(tested, paired[[value]] %in% TRUE, NA)
  }
  paired
}

rank_audit <- do.call(rbind, Map(function(fit, setting) {
  data.frame(setting = setting, fit$audit)
}, rankings, names(rankings)))
settings <- data.frame(
  contrast = contrast, measured_genes = length(tested), selected_genes = length(unique(hits)),
  ranked_genes = sum(de$eligible), min_size = 10L, max_size = 500L, fdr_cutoff = 0.05,
  seed = 1L, ties = "gene ID order", accession = example$accession
)
tables <- list(settings = settings, ora_terms = ora_terms, gsea_terms = gsea_terms,
               ora_hits = pair_genes(ora, "contributors", ora_terms),
               gsea_edges = pair_genes(gsea, "leading_edge", gsea_terms),
               ranking_audit = rank_audit)

output <- args[2L]
dir.create(output, recursive = TRUE)
exportXlsx(tables, filename = file.path(output, "enrichment-sensitivity.xlsx"))
for (name in names(tables)) {
  utils::write.table(tables[[name]], file.path(output, paste0(name, ".tsv")),
                     sep = "\t", quote = TRUE, row.names = FALSE, na = "")
}
fits <- c(stats::setNames(ora, paste0("ora-", names(ora))),
          stats::setNames(gsea, paste0("gsea-", names(gsea))))
for (name in names(fits)) exportEnrich(fits[[name]], file.path(output, name))
cat("Saved workbook, tables and replay bundles in", normalizePath(output), "\n")
