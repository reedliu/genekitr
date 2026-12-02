# Genekitr Quick Start

Start with three human genes from the bundled `geneList` example. Map their IDs, explore the KEGG Cell cycle pathway, run enrichment on the full experiment, and export a workbook. The V2 steps reuse the same ranking and pathway to check coverage, trace the genes driving a result, and look up TP53 in public data.

1. [Set up R](#set-up-r)
2. [Look up genes and convert IDs](#look-up-genes-and-convert-ids)
3. [Explore a KEGG gene set](#explore-a-kegg-gene-set)
4. [Run and plot ORA and GSEA](#run-and-plot-ora-and-gsea)
5. [Inspect a pathway and export results](#inspect-a-pathway-and-export-results)
6. [Try the V2 preview](#try-the-v2-preview)

## Set up R

Choose one installation. The first five steps work with either version. Annotation, gene sets and literature examples use online resources.

### Start with the stable release

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("clusterProfiler", ask = FALSE, update = FALSE)
install.packages("genekitr")
library(genekitr)
```

### Install the V2 preview

Use a separate R project library if you also use the stable release.

<details>
<summary>Show V2 installation commands</summary>

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("clusterProfiler", ask = FALSE, update = FALSE)
install.packages("remotes")
remotes::install_github("reedliu/genekitr", ref = "feat/gene-context-evidence", upgrade = "never")
library(genekitr)
```

</details>

## Look up genes and convert IDs

Convert three familiar gene symbols to Entrez IDs, the ID type used by the human KEGG collection in this example.

```r
genes <- c("TP53", "BRCA1", "EGFR")
mapped <- transId(genes, "entrez", org = "human", unique = TRUE, keepNA = TRUE)
mapped
```

```text
  input_id entrezid
1     TP53     7157
2    BRCA1      672
3     EGFR     1956
```

Use the converted IDs to retrieve the gene records. With `keepNA = TRUE`, rows with no match remain visible in `mapped`.

```r
ids <- setNames(mapped$entrezid, mapped$input_id)
gene_info <- genInfo(unname(ids), org = "human", unique = TRUE)
gene_info[c("input_id", "symbol", "chr")]
```

## Explore a KEGG gene set

A `geneset` collection stores term-to-gene pairs in `$geneset` and term names in `$geneset_name`. Find the members of KEGG Cell cycle and check which of the three genes belong to it.

```r
pathways <- geneset::getKEGG("hsa")
cell_cycle <- "hsa04110"
members <- as.character(pathways$geneset[[2]])
cell_cycle_ids <- unique(members[pathways$geneset[[1]] == cell_cycle])
names(ids)[ids %in% cell_cycle_ids]
```

```text
[1] "TP53"
```

## Run and plot ORA and GSEA

Load the full dataset containing those three genes. The names of `geneList` are Entrez IDs and its values are signed fold changes. The example uses an absolute fold-change cutoff of 1.5 for ORA.

```r
data("geneList", package = "genekitr")
background <- names(geneList)
selected <- background[abs(geneList) > 1.5]

ora <- genORA(selected, geneset = pathways, universe = background)
head(ora[c("Description", "Count", "p.adjust")])
plotEnrich(head(ora, 10), plot_type = "bubble", stats_metric = "p.adjust")
```

For ORA, use genes eligible for selection as the background. For GSEA, keep the full signed ranking so the test can use both ends of the list.

```r
ranked <- sort(geneList, decreasing = TRUE)
gsea <- genGSEA(ranked, geneset = pathways, set_seed = TRUE)
head(gsea$gsea_df[c("ID", "Description", "NES", "p.adjust")])
plotGSEA(gsea, plot_type = "bar", label_by = "description")
```

To use GO or Reactome, load a collection with `geneset::getGO()` or `geneset::getReactome()` and check its organism and member ID type before running enrichment.

## Inspect a pathway and export results

Return to Cell cycle. `NES` gives the direction of enrichment, and the leading-edge genes drive that enrichment. The full pathway membership is still available in `cell_cycle_ids` from step 3.

```r
cycle <- subset(gsea$gsea_df, ID == cell_cycle)
cycle[c("Description", "NES", "p.adjust", "core_enriched_count")]

leading_edge <- strsplit(cycle$core_enriched_geneID, "/", fixed = TRUE)[[1]]
head(leading_edge)
names(ids)[ids %in% leading_edge]
```

With the KEGG snapshot used here, Cell cycle has a negative NES. TP53 belongs to the pathway, but the leading-edge check returns `character(0)` for these three genes.

Save the gene annotation and both enrichment tables in one workbook. The V2 preview also includes an `analysis_info` sheet with enrichment settings and available annotation metadata.

```r
expoSheet(list(gene_info, ora, gsea$gsea_df),
          data_name = c("Gene annotation", "ORA", "GSEA"),
          filename = "genekitr_results.xlsx", dir = getwd(), overwrite = FALSE)
```

## Try the V2 preview

Run the first five steps with the V2 preview loaded, then continue below. [Install the preview](#install-the-v2-preview)

### Check inputs and trace cell-type enrichment

Check whether the full ranking and the KEGG collection overlap before running GSEA with new data.

```r
qc <- checkEnrich(ranked, method = "GSEA", geneset = pathways,
                       ranked_scope = "all_tested")
qc$issues
head(qc$term_coverage, 3)
```

To see how drivers differ across groups, use a small **simulated** differential expression table for NK and T cells. The example draws Entrez IDs from the same background and reuses the Cell cycle set. For real data, supply the complete table of tested genes for each group.

```r
inside <- c(ids[["TP53"]], head(setdiff(intersect(cell_cycle_ids, background), ids[["TP53"]]), 2))
outside <- head(setdiff(background, cell_cycle_ids), 5)
example_genes <- c(inside, outside)
de <- data.frame(
  gene_id = rep(example_genes, 2),
  group = rep(c("NK", "T"), each = length(example_genes)),
  log2fc = c(2, 1, 0, rep(0, 5), 0, 1, 2, rep(0, 5)),
  p_adjust = 0.8
)
de$p_adjust[de$log2fc > 0] <- 0.01

one_pathway <- data.frame(term = cell_cycle, gene = cell_cycle_ids)
fit <- cellEnrich(de, one_pathway, scope = "all_tested", min_gset_size = 1)
fit$drivers[c("group", "term_id", "gene_id", "input_row_id")]
```

`input_row_id` points back to `de`. Compare the original TP53 rows with its contribution to the pathway, then export the tables and the replay script. The group comparison describes the supplied DE results.

```r
tp53 <- geneContext(fit, ids[["TP53"]])
tp53$coverage
tp53$pathways[c("group", "term_id", "input_row_id")]
exportEnrich(fit, tempfile("genekitr-review-"))
```

```text
  group  term_id input_row_id
1    NK hsa04110            1
```

In the simulated data, TP53 is in both groups' tested backgrounds and contributes to Cell cycle in NK cells.

For grouped GSEA, pass `method = "GSEA"` with a signed `stat` column. [Worked single-cell example](https://github.com/reedliu/genekitr/blob/feat/gene-context-evidence/docs/v2/INPUT_DIAGNOSTICS.md#from-a-single-cell-de-table-to-pathway-evidence)

### Find candidate cell types from marker genes

Start with a gene symbol. `cellMarker("PTPRC")` shows why a single marker can point to several cell types. Then supply the tissue and the markers found together in your sample.

```r
markers <- cellMarker(c("P2RY12", "TMEM119"), org = "mouse",
                      tissue = "brain", view = TRUE)
```

The Chinese browser report shows microglia among the brain candidates, the markers behind each match, and the original database labels when you expand a row. For example, mouse brain records link both P2RY12 and TMEM119 to microglia, while blood records also link P2RY12 to platelets. You can omit `view` for a console summary and inspect `markers$evidence` in R.

Ranking starts with the number of your genes recorded for a candidate in the same tissue. Agreement requires the same gene, cell type and recorded tissue in both catalogues. The catalogues can share studies, and the candidates provide leads to check against your sample. Records outside the selected tissue or with an unrecognized tissue label remain available in `markers$other_tissues`. The first lookup downloads about 0.7 MB, then subsequent lookups use the cache. [PanglaoDB marker reference](https://panglaodb.se/markers.html) · [CellMarker_2024 download via Enrichr](https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=CellMarker_2024)

### Look up gene context

Follow up on TP53 using human tissue expression from GTEx and a breast cancer cohort from TCGA. Each source retains its own measurement scale.

```r
context <- geneContext("TP53", atlas = c("gtex", "tcga"),
                       study = "brca_tcga_pan_can_atlas_2018")
head(context$atlas$gtex$data)
context$atlas$tcga$summary
```

Use `geneContext("FOXP3", atlas = "immune")` to query the Human Protein Atlas Blood Atlas.

#### Look up expression for a gene list

Use `geneExpr()` with human genes to get a long-format table ready for plotting.

```r
x <- geneExpr(c("TP53", "FOXP3", "MBP"), atlas = c("gtex", "tcga", "immune", "dev"))
x$status
x$sources
subset(x$data, atlas == "immune" & gene == "FOXP3")
```

Use one atlas and its own expression scale per plot. `group` contains the tissue, Xena cancer code, immune cell or brain region. Xena also returns `sample_type`, and BrainSpan returns `stage`. `statistic` distinguishes medians from the published HPA values. Quartiles and counts are present where the source permits their calculation.

`atlas = "tcga"` queries the UCSC Xena TCGA Pan-Cancer Atlas cohort across 33 cancer types. The expression unit is Xena's published `log2(norm_value + 1)`. Use `study` to limit the query to specific cancers.

```r
pan <- geneExpr(c("TP53", "FOXP3"), atlas = "tcga")
unique(pan$data$group)
geneExpr("TP53", atlas = "tcga", study = c("BRCA", "LUAD"))
```

The first GTEx, HPA or BrainSpan query downloads the provider's archive into the Genekitr cache, approximately 7, 3 or 62 MB respectively. Later queries reuse it. Xena retrieves only the requested genes. To select the earlier cBioPortal profile, pass its full study ID, such as `"brca_tcga_pan_can_atlas_2018"`.

### Count and export PubMed papers

Look for TP53 studies in breast cancer organoids. `num` limits the article preview, while `trend = TRUE` counts all matches by publication year.

```r
topic <- c("breast cancer", "organoid")
lit <- getPubmed("TP53", topic, num = 10, trend = TRUE)
lit$TP53$summary
lit$TP53$plot
```

Reuse the same search and add `excel` to export all matching records. Rerun an interrupted export with the same search and path to resume.

```r
full <- getPubmed("TP53", topic, excel = "TP53-organoids.xlsx")
full$TP53$excel
```

Install and open Ollama, then run `setModel()` in the RStudio Console. Choose Qwen2.5 1.5B (about 1 GB) or Qwen3 8B (about 5.2 GB). The menu shows which models are installed. Genekitr downloads the selected model if needed and remembers your choice for PubMed questions and Chinese gene annotations. Run `setModel()` again to switch models. [One-time setup and natural-language examples](https://github.com/reedliu/genekitr/blob/feat/gene-context-evidence/docs/v2/GENE_CONTEXT.md#natural-language-literature-questions)

```r
setModel()
x <- getPubmed(question = "找小鼠脑中 Spp1 与髓鞘的原始研究", num = 10)
x$Spp1$query
```

#### If the model download fails

Open the Ollama app before importing the model. The same local model powers natural-language PubMed searches and Chinese gene summaries. [Ollama installers for macOS and Windows](https://ollama.com/download)

Download the GGUF file for your selected model in your browser.

| Ollama model name | File size | Mainland China | Other regions |
| --- | ---: | --- | --- |
| `qwen2.5:1.5b` | 1.12 GB | [ModelScope](https://modelscope.cn/models/Qwen/Qwen2.5-1.5B-Instruct-GGUF/resolve/master/qwen2.5-1.5b-instruct-q4_k_m.gguf) | [Hugging Face](https://huggingface.co/Qwen/Qwen2.5-1.5B-Instruct-GGUF/resolve/main/qwen2.5-1.5b-instruct-q4_k_m.gguf) |
| `qwen3:8b` | 5.03 GB | [ModelScope](https://modelscope.cn/models/Qwen/Qwen3-8B-GGUF/resolve/master/Qwen3-8B-Q4_K_M.gguf) | [Hugging Face](https://huggingface.co/Qwen/Qwen3-8B-GGUF/resolve/main/Qwen3-8B-Q4_K_M.gguf?download=true) |

In RStudio, select the downloaded file to create a `Modelfile` beside it.

```r
gguf <- file.choose()
writeLines(paste0("FROM ./", basename(gguf)),
           file.path(dirname(gguf), "Modelfile.genekitr"))
```

Open Terminal on macOS or PowerShell on Windows in that folder. Run the command that matches your download. [Ollama's GGUF import guide](https://docs.ollama.com/import)

```sh
# For Qwen2.5 1.5B
ollama create qwen2.5:1.5b -f Modelfile.genekitr
# For Qwen3 8B
ollama create qwen3:8b -f Modelfile.genekitr
```

Back in RStudio, run `setModel()` and pick the imported model marked as installed. After a successful import, you can delete the GGUF file from your Downloads folder to recover the space.

## More tasks

### Resolve mixed IDs and expand gene sets

Enable the shared V2 preview annotation to process mixed identifiers in a single query. The pathway ID from step 3 also works directly in `transId()`.

```r
options(genekitr.annotation_manifest_url = paste0(
  "https://genekitr-china.oss-accelerate.aliyuncs.com/",
  "info/gene/v2/staging/genes/latest.json"
))
mixed <- c("ENSG00000141510.18", "672", "HER2")
transId(mixed, "symbol", keepNA = TRUE)
genInfo(mixed)
head(transId(cell_cycle, c("symbol", "entrez")))
```

Pass a different gene-set collection through `geneset =`.

#### Add gene function summaries

`transId()` returns the requested IDs by default. Set `addinfo = TRUE` to read the English functional summaries when available.

```r
ids <- c("TP53", "BRCA1")
transId(ids, c("symbol", "entrez"), addinfo = TRUE)
```

`genInfo(..., fields = "all")` also shows summaries when the selected reference provides them. The shared annotation refreshes summaries monthly for human, mouse, rat and zebrafish. Older snapshots without this field can use legacy human and mouse summaries in `transId()`.

#### Explain genes and pathways in Chinese

Open Ollama and run `setModel()` once to choose a local model. [Manual setup](#if-the-model-download-fails)

```r
setModel()
info <- explainBio(c("TP53", "BRCA1"))
info[c("symbol", "gene_name_zh", "summary_zh")]

explainBio("hsa00190")
```

Pass an existing ORA or GSEA result and choose a term to see the pathway explanation alongside the observed evidence.

```r
path <- explainBio(gsea, term = cell_cycle)
path$pathways[c("term_name", "definition_zh", "source")]
path$evidence[c("NES", "p.adjust", "rank_direction")]
head(path$genes)
```

To explain a term from another `geneset` collection, pass the collection you used.

```r
hallmark <- geneset::getMsigdb(org = "human", category = "H")
explainBio("HALLMARK_GLYCOLYSIS", geneset = hallmark)
```

This also works with Reactome, WikiPathways, Enrichr and custom collections.
The `basis` column records whether the model used a public definition, a
description supplied with the collection, or the term title and available
gene symbols. The `context` column records the text for the last case.

You can also pass selected rows from `genInfo()` or `transId()` to `explainBio()`. For genes from other organisms, supply `org`. Definitions and functional summaries remain available for checking the model's explanation. Missing source text or model output appears as `NA`.

Earlier V2 previews used `translate = TRUE` in `genInfo()` or `transId()`. Use `explainBio()` for those calls.

### Annotate dbSNP variants

In V2, send rsIDs in a separate query. The default assemblies are human GRCh38 and mouse GRCm39. For human GRCh37, set `hgVersion = "v19"`.

```r
genInfo("rs429358", org = "human")
annotateSnp("rs13475749", org = "mouse")
```

### Import enrichment results

Use an `enrichGO()` object from clusterProfiler or a downloaded PANTHER or ShinyGO file. Install `rio` for file import.

```r
# ego is your clusterProfiler enrichGO() result.
plotEnrich(head(importCP(ego, type = "go"), 10), plot_type = "dot")
plotEnrich(head(importPanther("panther.txt"), 10), plot_type = "dot", stats_metric = "qvalue")
plotEnrich(head(importShinygo("shinygo.csv"), 10), plot_type = "dot", stats_metric = "qvalue")
```

### Search papers by gene and topic

```r
papers <- getPubmed("TP53", "breast cancer", num = 10)
head(papers$TP53)
```

For the remaining tasks, start with the R help for the function you need.

| Task | Use |
| --- | --- |
| Convert an Affymetrix probe | `transProbe("202763_at", "symbol", platform = "affy_hg_u133_plus_2")` |
| Plot differential expression or overlaps | `data("deg", package = "genekitr")`, then `plotVolcano(deg, "p.adjust")`, or `plotVenn()` with a list of gene vectors |
| Customize a plot | Add `plot_theme(main_text_size = 10)` to an enrichment plot |
| Compare up- and downregulated pathways | `plotEnrichAdv(up_ora, down_ora)` |
| Simplify redundant GO terms | `simGO(go_results)` |
| Audit mapping or compare annotation releases in V2 | `auditId()`, `compareAnnotationVersions()` |
| Compare mapping tools against a labeled reference in V2 | `scoreId()`, `compareId()` |

[Package website](https://www.genekitr.fun/) · [Report an issue](https://github.com/reedliu/genekitr/issues)
