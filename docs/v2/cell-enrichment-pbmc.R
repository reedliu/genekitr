# Paired interferon-beta stimulation from GSE96583.
# Requires the V2 preview, muscat, edgeR, limma, DESeq2 and org.Hs.eg.db.
library(genekitr)
data("example_sce", package = "muscat")

example_sce$donor <- sub("^(ctrl|stim)", "", example_sce$sample_id)
bulk <- cellBulk(example_sce, sample = "sample_id", cell = "cluster_id",
                 condition = "group_id", donor = "donor", min_cells = 10)
bulk$replicates
de <- cellDE(bulk, c("ctrl", "stim"), paired = TRUE, compare = TRUE)
attr(de, "coverage")
head(de)
candidate <- c("ISG15", "SHFM1")
subset(de, group == "B cells" & gene_id %in% candidate)
subset(attr(de, "methods"), group == "B cells" & gene_id %in% candidate)
plotVolcano(subset(de, group == "CD4 T cells"))

terms <- c("GO:0034340", "GO:0006955", "GO:0006954")
annotation <- AnnotationDbi::select(org.Hs.eg.db::org.Hs.eg.db, keys = terms,
                                    keytype = "GOALL", columns = "SYMBOL")
gs <- unique(na.omit(annotation[c("GOALL", "SYMBOL")]))
ora <- cellEnrich(de, gs, scope = "all_tested", direction = "up",
                      reference = "B cells")
gsea <- cellEnrich(de, gs, scope = "all_tested", method = "GSEA",
                       reference = "B cells")

for (fit in list(ora, gsea)) {
  i <- fit$drivers$input_row_id
  stopifnot(length(i) > 0L,
            identical(fit$drivers$input_id, de$gene_id[i]),
            identical(fit$drivers$group, de$group[i]))
  print(fit$results)
}
print(genContext(gsea, "ISG15")$coverage)
