# Genekitr Quick Start

[Stable release](#start-with-the-stable-release) · [V2 preview](#try-the-v2-preview) · [Package website](https://www.genekitr.fun/)

## Start with the stable release

Run once in R. Annotation, gene sets and literature examples use online resources.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("clusterProfiler", ask = FALSE, update = FALSE)
install.packages("genekitr")
library(genekitr)
```

### Look up genes and convert IDs

Get annotation for a gene list, then convert the same list for downstream analysis. `keepNA = TRUE` keeps unmatched inputs in the result.

```r
genes <- c("TP53", "BRCA1", "EGFR")
genInfo(genes, org = "human")
transId(genes, c("entrez", "ensembl", "uniprot"), org = "human", keepNA = TRUE)

# Convert an Affymetrix probe to a human gene symbol
transProbe("202763_at", "symbol", platform = "affy_hg_u133_plus_2")
```

### Run and plot ORA and GSEA

The bundled `geneList` is a human fold-change vector named with Entrez IDs. Use selected genes for ORA, all genes eligible for selection as the ORA background, and the full signed ranking for GSEA.

```r
data("geneList", package = "genekitr")
background <- names(geneList)
selected <- background[abs(geneList) > 1.5]
pathways <- geneset::getKEGG("hsa")

ora <- genORA(selected, geneset = pathways, universe = background)
plotEnrich(head(ora, 10), plot_type = "bubble", stats_metric = "p.adjust")

gsea <- genGSEA(sort(geneList, decreasing = TRUE), geneset = pathways, set_seed = TRUE)
head(gsea$gsea_df)
plotGSEA(gsea, plot_type = "bar", label_by = "description")

expoSheet(list(ora, gsea$gsea_df), data_name = c("ORA", "GSEA"),
          filename = "genekitr_results.xlsx", dir = getwd(), overwrite = FALSE)
```

Use `geneset::getGO("human", ont = "bp")` for GO or `geneset::getReactome("human")` for Reactome. Match organism and gene ID type across inputs.

<details>
<summary>More plots and GO cleanup</summary>

```r
data("deg", package = "genekitr")
plotVolcano(deg, "p.adjust")
plotVenn(list(screen_a = c("TP53", "BRCA1"), screen_b = c("TP53", "EGFR")))
plotEnrich(head(ora, 10), plot_type = "bar") + plot_theme(main_text_size = 10)

# up_ora and down_ora are ORA tables from up- and downregulated genes.
plotEnrichAdv(head(up_ora, 10), head(down_ora, 10))
```

For semantic grouping of redundant GO terms, use `simGO(go_results)` with a Genekitr GO result and install its optional dependencies as shown in `?simGO`.

</details>

### Import enrichment results

Start with the object from clusterProfiler or an exported results file. Install `rio` for the two file importers. Replace the example filenames with your own.

```r
# ego is an enrichGO() result from clusterProfiler.
cp <- importCP(ego, type = "go")
plotEnrich(head(cp, 10), plot_type = "dot", stats_metric = "p.adjust")

panther <- importPanther("panther.txt")
plotEnrich(head(panther, 10), plot_type = "dot", stats_metric = "qvalue")

shinygo <- importShinygo("shinygo.csv")
plotEnrich(head(shinygo, 10), plot_type = "dot", stats_metric = "qvalue")
```

Use `as.enrichdat(your_table)` to normalize recognized column names in another enrichment table. Check `?plotEnrich` for the fields your plot needs.

### Search papers by gene and topic

```r
papers <- getPubmed("TP53", "glioblastoma", num = 10)
head(papers$TP53)
```

## Try the V2 preview

### Install the V2 preview

Run in a separate R project library if you also use the stable release.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("clusterProfiler", ask = FALSE, update = FALSE)
install.packages("remotes")
remotes::install_github("reedliu/genekitr", ref = "feat/gene-context-evidence", upgrade = "never")
library(genekitr)
```

### Resolve mixed IDs and expand gene sets

Enable the published preview annotation for mixed-ID queries. Add `addinfo = TRUE` when you want RefSeq summaries. The preview currently uses the 2024-10-16 human and mouse snapshots for these summaries when the shared annotation lacks the field. Missing summaries are `NA`.

```r
options(genekitr.annotation_manifest_url = paste0(
  "https://genekitr-china.oss-accelerate.aliyuncs.com/",
  "info/gene/v2/staging/genes/latest.json"
))

mixed <- c("ENSG00000141510.18", "672", "HER2")
transId(mixed, "symbol", keepNA = TRUE)
genInfo(mixed)

head(transId("GO:0006915", "symbol", org = "mouse"))
head(transId("hsa04110", c("symbol", "entrez"), addinfo = TRUE))
```

To expand Reactome or your own collections, pass the result of `geneset::getReactome()` or a two-column term-to-gene table through `geneset =`.

### Annotate dbSNP variants

Get positions, alleles and consequence terms. Query gene IDs and rsIDs separately. Use `hgVersion = "v19"` for human GRCh37. The default is GRCh38 for human and GRCm39 for mouse.

```r
genInfo(c("rs429358", "rs630496"), org = "human")
annotateSnp("rs13475749", org = "mouse")
```

### Check inputs and trace cell-type enrichment

This four-row example uses synthetic DE results and gene sets. In your analysis, pass the complete DE table for each group with the same gene ID type as the gene sets. The results show which input rows contributed to a pathway and allow descriptive comparisons across groups.

```r
de <- data.frame(gene_id = c("A", "B", "A", "B"),
                 group = rep(c("NK", "T"), each = 2),
                 log2fc = c(1.2, 0.1, 0.3, 1.4),
                 p_adjust = c(0.01, 0.8, 0.6, 0.02))
sets <- data.frame(term = c("T1", "T2"), gene = c("A", "B"))

qc <- checkEnrichInput("A", method = "ORA", universe = c("A", "B"),
                       geneset = sets, min_gset_size = 1)
qc$issues

fit <- cellEnrichment(de, sets, scope = "all_tested", min_gset_size = 1)
fit$results
fit$drivers
exportEnrichment(fit, tempfile("genekitr-review-"))
```

Use `method = "GSEA"` with a signed `stat` column for leading-edge evidence. For precomputed rankings, use `compareGSEA()` with `gseaPathway(fit, term_id)` on its result. Use `compareORA()` for precomputed gene lists and their group backgrounds. [Worked single-cell example](https://github.com/reedliu/genekitr/blob/feat/gene-context-evidence/docs/v2/INPUT_DIAGNOSTICS.md#from-a-single-cell-de-table-to-pathway-evidence)

<details>
<summary>Audit IDs and check for changes between gene-set releases</summary>

```r
ref <- data.frame(gene_id = c("A", "B"), symbol = c("GENEA", "GENEB"),
                  alias = c("OLD_A; SHARED", "SHARED"))
audit <- auditId(c("OLD_A", "SHARED", "UNKNOWN"), ref)
audit$mapping
audit$candidates

# Continue with sets from the previous example.
new_sets <- rbind(sets, data.frame(term = "T1", gene = "C"))
change <- compareAnnotationVersions("A", c("A", "B", "C"), sets, new_sets,
                                    min_gset_size = 1)
change$membership_changes
```

For evaluations against labeled truth, use `scoreIdMappings()` and `compareIdMappings()`. [Benchmark inputs and replay](https://github.com/reedliu/genekitr/blob/feat/gene-context-evidence/docs/v2/ID_BENCHMARK.md)

</details>

### Look up gene context

See where a human gene is expressed in normal tissues, a selected TCGA study, or immune cell types. Each source retains its own units.

```r
context <- geneContext("TP53", atlas = c("gtex", "tcga"),
                       study = "brca_tcga_pan_can_atlas_2018")
head(context$atlas$gtex$data)
context$atlas$tcga$summary

immune <- geneContext("FOXP3", atlas = "immune")
immune$atlas$immune$summary
```

### Count and export PubMed papers

`num` sets the size of the R preview. Annual counts and the optional Excel workbook cover all records matching the query.

```r
lit <- getPubmed("TP53", "glioblastoma", num = 10, trend = TRUE)
lit$TP53$summary
lit$TP53$plot

# Add a narrower topic to try a smaller full export.
full <- getPubmed("TP53", c("glioblastoma", "organoid"),
                  excel = "TP53-glioblastoma-organoid.xlsx")
full$TP53$excel
```

Reuse the same arguments and Excel path to resume an interrupted export.

With Ollama running locally and model `qwen2.5:1.5b` installed, use a question in Chinese or English. Inspect the generated query before interpreting the results. [Ollama setup and PubMed options](https://github.com/reedliu/genekitr/blob/feat/gene-context-evidence/docs/v2/GENE_CONTEXT.md#natural-language-literature-questions)

```r
lit <- getPubmed(question = "找小鼠脑中 Spp1 与髓鞘的原始研究", num = 10)
lit$Spp1$query
lit$Spp1$papers
```

Open function help in R with `?transId`, `?genORA` or `?getPubmed`. [Report an issue](https://github.com/reedliu/genekitr/issues)
