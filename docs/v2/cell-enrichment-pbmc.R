# Run from an R session with genekitr, muscat, edgeR and org.Hs.eg.db installed.
# Paired interferon-beta stimulation data from GSE96583.
library(genekitr)
data("example_sce", package = "muscat")

pseudobulk <- muscat::aggregateData(example_sce, assay = "counts",
                                    by = c("cluster_id", "sample_id"))
sample_id <- colnames(pseudobulk)
donor <- factor(sub("^(ctrl|stim)", "", sample_id))
condition <- factor(ifelse(grepl("^stim", sample_id), "stim", "ctrl"),
                    levels = c("ctrl", "stim"))
design <- model.matrix(~ donor + condition)

de <- do.call(rbind, lapply(SummarizedExperiment::assayNames(pseudobulk), function(group) {
  counts <- SummarizedExperiment::assay(pseudobulk, group)
  dge <- edgeR::DGEList(counts)
  keep <- edgeR::filterByExpr(dge, group = condition)
  dge <- edgeR::normLibSizes(dge[keep, , keep.lib.sizes = FALSE])
  dge <- edgeR::estimateDisp(dge, design)
  fit <- edgeR::glmQLFit(dge, design)
  result <- edgeR::glmQLFTest(fit, coef = "conditionstim")$table
  data.frame(gene_id = rownames(result), group = group, log2fc = result$logFC,
             p_adjust = p.adjust(result$PValue, method = "BH"),
             stat = sign(result$logFC) * sqrt(result$F))
}))

terms <- c("GO:0034340", "GO:0006955", "GO:0006954")
annotation <- AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, keys = terms,
                                    keytype = "GOALL", columns = "SYMBOL")
gs <- unique(na.omit(annotation[c("GOALL", "SYMBOL")]))
ora <- cellEnrichment(de, gs, scope = "all_tested", direction = "up",
                      reference = "B cells")
gsea <- cellEnrichment(de, gs, scope = "all_tested", method = "GSEA",
                       reference = "B cells")

for (fit in list(ora, gsea)) {
  i <- fit$drivers$input_row_id
  stopifnot(length(i) > 0L,
            identical(fit$drivers$input_id, de$gene_id[i]),
            identical(fit$drivers$group, de$group[i]))
  print(fit$results)
}
print(geneContext(gsea, "ISG15")$coverage)
