# Genekitr Quick Start

Start with three human genes from the bundled `geneList` example. Map their IDs, explore the KEGG Cell cycle pathway, run enrichment on the full experiment, and export a workbook. The V2 steps reuse the same ranking and pathway to check coverage, trace the genes driving a result, and look up TP53 in public data.

1. [Set up R](#set-up-r)
2. [Look up genes and convert IDs](#look-up-genes-and-convert-ids)
3. [Explore a KEGG gene set](#explore-a-kegg-gene-set)
4. [Run and plot ORA and GSEA](#run-and-plot-ora-and-gsea)
5. [Inspect a pathway and export results](#inspect-a-pathway-and-export-results)
6. [Try the V2 preview](#try-the-v2-preview)
7. [Open function help in RStudio](#open-function-help-in-rstudio)

The V2 learning path continues from the Cell cycle example to a brain-development locus and a cohort association. [Worked examples](https://reedliu.github.io/genekitr/learning-path.html)

## Set up R

Choose one installation. The first five steps cover both versions, with an export example for each. Annotation, gene sets and literature examples use online resources.

### Start with the stable release

On a fresh R installation, install the CRAN release’s Bioconductor dependency first.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("clusterProfiler", ask = FALSE, update = FALSE)
install.packages("genekitr")
library(genekitr)
```

### Install the V2 preview

The V2 preview runs ORA in R and GSEA with `fgsea`. Use a separate R project library if you also use the stable release.

<details>
<summary>Show V2 installation commands</summary>

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("edgeR", "fgsea", "qvalue"), ask = FALSE, update = FALSE)
install.packages("remotes")
remotes::install_github("reedliu/genekitr", ref = "feat/gene-context-evidence", upgrade = "never")
library(genekitr)
```

</details>

If a dependency download fails on macOS, restart R, set the CRAN mirror with `options(repos = c(CRAN = "https://cran.r-project.org"))`, and rerun the installation. Keep Bioconductor packages on the release for your R version.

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

With the V2 preview, save the full `gsea` object to reuse its statistics in a pathway table. [Save and redraw a GSEA result](https://reedliu.github.io/genekitr/enrichment.html#save-gsea)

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

Save the gene annotation and both enrichment tables in one workbook. Use the following call in the V2 preview. It also includes an `analysis_info` sheet with enrichment settings and available annotation metadata.

```r
exportXlsx(list(gene_info, ora, gsea$gsea_df),
          data_name = c("Gene annotation", "ORA", "GSEA"),
          filename = "genekitr_results.xlsx", dir = getwd(), overwrite = FALSE)
```

On the stable CRAN release, call `expoSheet()` with the same arguments.

## Try the V2 preview

Run the first five steps with the V2 preview loaded, then continue below. [Install the preview](#install-the-v2-preview)

Use **Basic** functions to get gene-level data. Use **Pro** when you have a specific question about those measurements. [Correlation and survival](#pro-analyze-correlation-and-survival)

### Choose a starting point

| What you have | Start here | Where to go next |
| --- | --- | --- |
| A gene or an alias | `transId()` and `genInfo()` to verify its ID | Check where it is expressed with `genExpr()`. [Expression examples](#look-up-expression-for-a-gene-list) |
| A gene locus or an ATAC peak | `genRegion()` to find nearby features and available contacts | Use `plotRegion()` to read the tracks, `genBind()` for binding near a TSS, and `genReg()` for responses after perturbation. [Region examples](#check-regulatory-evidence-near-a-gene-or-peak) · [Binding](https://reedliu.github.io/genekitr/genbind.html) · [Perturbation](https://reedliu.github.io/genekitr/reference.html#genreg) |
| A variant associated with RNA expression | `genQtl()` to compare the effect allele across tissues | Pass its `rsid` to `genGwas()` to find published traits. [eQTL to GWAS example](#follow-an-eqtl-variant-into-published-gwas) |
| A candidate cancer gene | `genMut()` with `expr` to retrieve mutation status and RNA from the same TCGA samples | Use `plotMut()` to compare within sample type. [TCGA example](#match-tcga-mutations-to-expression-by-sample) |
| Two genes, two assays or a survival endpoint | `genCor()` or `genSurv()` | Plot matched observations or survival curves. [Pro examples](#pro-analyze-correlation-and-survival) |
| Seurat or SingleCellExperiment object | `cellBulk()` and `cellDE()` for sample-level DE | Pass the full result to `cellEnrich()`. [Single-cell example](#analyze-single-cell-rna-seq-by-sample) |
| Differential expression results by cell type | `cellEnrich()` to compare pathway results | Give the result and a candidate gene to `genContext()` to trace it back to the input rows. [Cell-type enrichment example](#check-inputs-and-trace-cell-type-enrichment) |

### Find valid parameter values

Start with the input you already have. The lookup returns labels or IDs you can copy into the analysis call. Use the same source and species in both calls when those arguments apply. If a search matches several labels, select one by its full name or ID.

| If you need to fill in | Run this first | Use this from the result |
| --- | --- | --- |
| `disease` for a gene–drug or gene–disease query | `genDrug("TNFSF15", output = "choices")` or `genDis("GIGYF1", output = "choices")` | `disease_id` or the reported disease name from that function. |
| `endpoint` for a trial | `genTrial("NCT04996797", endpoint = "remission", output = "choices")` | `endpoint` for the exact title, or `outcome_index` for the current revision of a single trial. |
| `study` for colocalisation | `genColoc("rs174546", output = "choices")` | `study` for the GWAS ID. Narrow the list with a phenotype keyword if needed. |
| `study` for a cancer cohort | `listStudies("lung")` or `listStudies(source = "cptac")` | `study` for the code or `name` for the full cancer name. |
| `study` for a mouse tumor model | `listStudies(source = "mouse_tumor")` | Copy `study` to `genExpr(..., org = "mouse", atlas = "tumor")`. |
| `platform` for a microarray | `transProbe(org = "human")` | Copy `platform` to the probe conversion call. |
| `tissue` or `cell` for an atlas | `listBiosamples("liver", source = "qtl")` or `listBiosamples("T cell", source = "immune")` | Copy the name, or set `details = TRUE` and reuse the command in `call` where available. |

For your own table, check `names(data)` before choosing measurement or metadata columns. For grouped enrichment, use `fit$results$term_id` and `fit$results$group` to choose a pathway and group. [Pathway tracing](https://reedliu.github.io/genekitr/enrichment.html#pathwaygenes)

For TNFSF15, the indication list gives `MONDO_0005101` for ulcerative colitis. In ARTEMIS-UC, searching for `"remission"` brings up several endpoints. Check the population and follow-up time, then copy the title for the outcome you want.

```r
genDrug("TNFSF15", output = "choices")
uc <- genDrug("TNFSF15", disease = "MONDO_0005101")

genTrial("NCT04996797", endpoint = "remission", output = "choices")
endpoint <- "Percentage of Participants in Cohort 1 Achieving Clinical Remission"
arms <- genTrial("NCT04996797", endpoint = endpoint)
arms[c("arm", "percent", "n")]
```

[Drug indications and trial outcomes](https://reedliu.github.io/genekitr/variants.html#gendrug) · [Cohort and biosample lookup](https://reedliu.github.io/genekitr/expression.html#listbiosamples)

### Analyze single-cell RNA-seq by sample

With raw counts and metadata named `sample_id`, `cell_type`, `condition` and, for repeated samples, `donor_id`:

```r
de <- cellDE(sc)    # for example, two conditions named control and treated
head(de)
attr(de, "coverage")
```

The message shows the comparison and donor design. Positive `log2fc` means higher expression in the second condition. With other metadata names or more than two conditions, specify the relevant columns and the two groups in reference-first order.

```r
de <- cellDE(sc, c("baseline", "week4"), sample = "specimen",
             cell = "annotation", condition = "visit", donor = "patient")
plotVolcano(subset(de, group == "CD4 T cells"))
fit <- cellEnrich(de, sets, scope = "all_tested")
genContext(fit, "ISG15")$coverage
```

Use gene sets with IDs matching `de$gene_id`. Pass the full `de` table to enrichment to keep each cell type's tested gene background. [Runnable example with paired PBMC data](https://github.com/reedliu/genekitr/blob/feat/gene-context-evidence/docs/v2/cell-enrichment-pbmc.R)

To compare methods in the same call, install `limma` and `DESeq2` with `BiocManager::install(c("limma", "DESeq2"))`. Use `compare = TRUE` to retain edgeR ranking and see which effects agree in direction.

```r
de <- cellDE(sc, compare = TRUE)
head(de)
subset(attr(de, "methods"), group == "B cells" & gene_id == "ISG15")
```

`reference_cpm` and `comparison_cpm` are medians across donor libraries. The two detected columns count donors with nonzero counts. In the paired PBMC example, ISG15 is up across all three B-cell fits. SHFM1 changes direction across methods and has weak statistical support. `agreement` describes direction only.

### Adjust for a sample covariate or test a cell-type interaction

Use sample metadata columns such as batch with `adjust`. Each sample supplies one value per covariate. Inspect `attr(de, "design")` for terms absorbed by the donor effect and `attr(de, "coverage")` for unestimable designs.

```r
de <- cellDE(sc, adjust = "batch")
attr(de, "design")
```

Use `cells = c(reference, comparison)` to test whether two cell types respond differently to the same condition. Both types must be available from the same biological specimen. If assays are stored as separate files, use the specimen ID as the sample column.

```r
interaction <- cellDE(sc, cells = c("B cells", "CD14+ Monocytes"))
attr(interaction, "coverage")
subset(interaction, gene_id == "ISG15")
p <- plotVolcano(interaction) +
  ggplot2::labs(x = "Treatment effect in CD14 minus B cells (log2 CPM)")
ggplot2::ggsave("cell-interaction.pdf", p, width = 6, height = 4)
```

Positive effects mean the treatment response is more positive in the second cell type. The result includes 95% confidence intervals and BH-adjusted P values. Set `paired = TRUE` for repeated donors and use `adjust` for varying sample covariates where the study design supports estimation.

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
tp53 <- genContext(fit, ids[["TP53"]])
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

### Look up gene context

```r
genContext("CD274")                  # GTEx tissue expression
genContext("CD274", study = "SKCM")  # TCGA melanoma expression
```

The console shows an evidence preview. Open `x$evidence` for sample coverage and source links. Export the full table and available details with `exportXlsx(x)`.

Follow up on TP53 using human tissue expression from GTEx and a breast cancer cohort from TCGA. Each source retains its own measurement scale.

```r
context <- genContext("TP53", atlas = c("gtex", "tcga"),
                       study = "brca_tcga_pan_can_atlas_2018")
head(context$atlas$gtex$data)
context$atlas$tcga$summary
```

Use `genContext("FOXP3", atlas = "immune")` to query the Human Protein Atlas Blood Atlas.

#### Review and export a candidate list

~~~r
protein <- genProt(c("CD274", "B2M"), study = "LUSC")
x <- genContext(c("cd274", "29126", "B2M"), protein = protein)
x$mapping
x$evidence
exportXlsx(x, filename = "candidates.xlsx")
~~~

The mapping table records one decision per input. Look under `genes` for details by gene. The workbook includes evidence, mappings, available detail tables and sources.

Check `x$problems` for the failed source. Run `retryContext(x)` to retry unavailable atlas and PubMed queries while keeping the completed evidence. Export the updated result with `exportXlsx()`.


#### Check cross-assay coverage

See how many melanoma samples have both JAK1 variant status and CD274 RNA,
methylation or copy number. Add a separate lung cancer cohort for RNA–protein coverage.

```r
variants <- genMut("JAK1", study = "SKCM", expr = "CD274",
                   meth = "cg02823866", cna = "CD274", classify = TRUE)
protein <- genProt("CD274", study = "LUAD")
genContext("CD274", variants = variants, protein = protein)
```

Use `n` and `total` to check available pairs by study and sample type. [Online function guide](https://reedliu.github.io/genekitr/reference.html#check-cross-assay-coverage)

#### Check expression for a developmental candidate

Find candidates supported by fetal OPC chromatin contacts, then check the developmental expression of one of those genes in BrainSpan.

```r
locus <- genRegion("chr10:112945000-113031000", flank = 0, cell = "OPC")
brain <- genContext("TCF7L2", links = genLink(locus), atlas = "dev",
                    tissue = "occipital neocortex")
brain
brain$atlas$dev$data[c("group", "stage", "expression", "donors")]
brain$regulatory$shared
```

BrainSpan downloads and caches the blocks needed for the query. Large batches or unavailable blocks use the original archive. The example returns one donor at each of two ages. Read the donor counts alongside expression. The contact track comes from fetal OPC samples in a separate study. Use `exportXlsx(brain)` for the shared contact intervals and candidate names from both annotations. [Region and contact guide](https://reedliu.github.io/genekitr/reference.html#genregion)

#### Follow a candidate across developmental RNA and chromatin data

Look up myelin-related expression in BrainSpan, check fetal cerebrum cell-type coverage, and inspect the GRCh38 contact bins and candidate elements near TCF7L2.

```r
brain <- genExpr(c("MBP", "PDGFRA", "TCF7L2"), atlas = "dev", output = "full")
head(brain)

fetal <- genExpr(c("TCF7L2", "LOC124902502"), atlas = "fetal",
                 tissue = "Cerebrum", output = "full")
subset(fetal, group == "Oligodendrocytes")

window <- genRegion("chr10:112945000-113031000", cell = "OPC", flank = 0)
subset(window, type == "OPC contact", select = c(gene, start, end))
plotRegion(window)
```

BrainSpan's MBP summaries provide tissue-level developmental context. The fetal cell atlas reports TCF7L2 in the group labelled Oligodendrocytes and lacks LOC124902502 in its source gene annotation. The contact track nominates both genes. Two complete ENCODE elements within the overlapping OPC accessibility and low-methylation interval fall entirely in the TCF7L2 contact bin. A third straddles both bins. Follow-up can measure both transcripts for each element. Published fetal glial tracks also show accessibility and low methylation at the two elements in other cell types. [BrainSpan](https://www.brainspan.org/static/download.html) · [Fetal cell atlas](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156793) · [Fetal glial atlas](https://doi.org/10.1038/s41586-026-10987-6)

#### Find tissue and cell names

```r
listBiosamples("liver", id = "FADS1")
listBiosamples("T cell", source = "immune")
genExpr("FADS1", atlas = "gtex", tissue = "liver")
```

Use the same source as your analysis and copy the label from the `name` column. [Online function guide](https://reedliu.github.io/genekitr/reference.html#listbiosamples)

#### Compare tissue eQTLs for a gene

Check whether the same allele has similar effects in the tissues you plan to study. Run `genQtl()` to see the supported names. Short names such as `"blood"` work directly. A broad name such as `"brain"` lists the matching regions.

```r
genQtl()
tissues <- c("liver", "blood")
x <- genQtl("FADS1", tissues, rsid = "rs174546", output = "full")
plotQtl(x)
genQtl("FADS1", tissues, n = 3, output = "compare")
```

To show the distribution and sample count for each genotype, request the expression observations.

```r
obs <- genQtl("FADS1", tissues, rsid = "rs174546", output = "genotype")
plotQtl(obs)
```

`compare` aligns the same variant and alleles across tissues. For mouse BXD liver, pass the reported transcript peaks to the same plotting function.

```r
plotQtl(genQtl("Tcf7l2", "Liver", org = "mouse", n = Inf))
```

[Online function guide](https://reedliu.github.io/genekitr/reference.html#genqtl) · [Plot examples](https://reedliu.github.io/genekitr/reference.html#plotqtl)

#### Follow an eQTL variant into published GWAS

```r
genGwas("rs174546", n = 5, output = "full")
```

Use the study accession and PMID to trace each human trait association. [Online function guide](https://reedliu.github.io/genekitr/reference.html#gengwas)

#### Match TCGA mutations to expression by sample

Check how `CD274` expression is distributed across SKCM sample types, then retrieve the RNA and `JAK1` mutation status from the same TCGA samples.

```r
context <- genContext("CD274", atlas = "tcga", study = "SKCM")
context$atlas$tcga$data
```

The context table uses Xena. Use the following cBioPortal sample table for mutation-stratified comparisons.

```r
samples <- genMut("JAK1", study = "SKCM", expr = c("CD274", "B2M"), classify = TRUE)
set.seed(247)
fit <- genMutEffect(samples, expr = "CD274")
fit
p <- plotMut(fit)
p
ggplot2::ggsave("SKCM-CD274.pdf", p, width = 7.2, height = 3.9)
```

Check exclusions, small-group influence and the pooled mutation comparison.

```r
attr(fit, "audit")
attr(fit, "influence")
genMutEffect(samples, expr = "CD274", group = "status")
```

Among metastases, 15 patients have only missense variants and 4 have a stop-gain or splice-site variant. The two groups have different directions for their median RNA differences. The small group is described by its original values and leave-one-out range. Use `group = "cna_ERBB2"` on a matched ERBB2 table to compare copy-number groups against the neutral group. [Online function guide](https://reedliu.github.io/genekitr/reference.html#genmuteffect)

#### Match tumor methylation to RNA in the same samples

Find HM450 probes by gene, then compare a selected probe with RNA measured in the same samples. The catalog reports the probe's annotated transcript region and the number of complete pairs in each sample type.

```r
probes <- genMut("CD274", study = "SKCM", output = "probes")
probes

probe <- "cg02823866"  # A TSS200 probe listed for CD274
x <- genMut("CD274", study = "SKCM", expr = "CD274", meth = probe)
set.seed(247)
fit <- genCor(data = x, x = paste0("methylation_", probe),
              y = "expression_CD274", by = "sample_type")
fit$summary
p <- plotCor(fit)
ggplot2::ggsave("cd274-skcm.pdf", p, width = 7, height = 3)
```

```r
x <- genMut("JAK1", study = "SKCM", expr = "CD274", meth = "cg02823866")
m <- subset(x, sample_type == "Metastatic" & status != "not_profiled")
with(m, cor(methylation_cg02823866, expression_CD274,
            method = "spearman", use = "complete.obs"))
```

The result table links JAK1 mutation status, CD274 RNA and the selected CD274 probe by sample ID. For cg02823866, the metastases have 367 RNA–methylation pairs, with 363 also profiled for JAK1 variants. The corresponding counts for cg15837913 are 366 and 362. Analyze primary tumors and metastases separately and check the probe annotation. [Online function guide](https://reedliu.github.io/genekitr/reference.html#genmut)

Add `cna = "CD274"` to the same call for a `cna_CD274` column with GISTIC calls from −2 (deep deletion) to 2 (amplification). Check the available calls by sample type with `with(x, table(sample_type, is.na(cna_CD274)))`. [Online function guide](https://reedliu.github.io/genekitr/reference.html#genmut)

#### Check whether RNA and protein track together

```r
x <- genProt(c("CD274", "B2M"), study = "LUAD")
with(x, table(gene, paired = is.finite(rna) & is.finite(protein)))
plotProt(x)
```

The table keeps each gene and sample even when a measurement is missing. The plot shows paired measurements and sample counts. Set `study = "LUSC"` or `"GBM"` for the other CPTAC cohorts. [Online function guide](https://reedliu.github.io/genekitr/reference.html#genprot)

#### Check protein abundance in normal tissues

```r
human <- genProt("MBP", study = "normal", tissue = c("cerebral cortex", "liver"))
mouse <- genProt("Mbp", org = "mouse", tissue = c("hippocampus", "liver"))
plotProt(mouse)
```

Use `genProt(study = "normal")` or `genProt(org = "mouse")` to browse tissue names. Human values are MS intensity and mouse values are log10 iBAQ. [Online function guide](https://reedliu.github.io/genekitr/reference.html#genprot)

#### Choose species, tissue and disease context

Use `org` for species, `tissue` for an anatomical site, and `study` for a named cohort or model. In expression and protein queries, `condition` selects available samples. `"normal"` selects the healthy reference, `"adjacent"` selects tumor-adjacent tissue, and `"tumor"` selects tumor samples in the supported cancer sources. Use `output = "contrast"` to retrieve disease-versus-control estimates.

```r
genExpr("SFTPC", org = "human", study = "LUAD", condition = c("tumor", "adjacent"))
genProt("SFTPC", org = "human", study = "LUAD", tissue = "lung", output = "contrast")
listBiosamples(source = "prot", org = "mouse", condition = "disease")
genProt("Arl8b", org = "mouse", study = "5xFAD", tissue = "hippocampus", output = "contrast")
```

Condition filters apply where the source identifies the groups. The Toil RNA example keeps TCGA tumor and adjacent samples separate and can also show GTEx normal tissue. The HPA protein example returns the published comparison on its own scale. For binding and regulatory queries, `org` selects species and `cell` selects the available biosample. [Online protein guide](https://reedliu.github.io/genekitr/reference.html#genprot) · [RNA guide](https://reedliu.github.io/genekitr/reference.html#genexpr)

#### Check regulatory evidence near a gene or peak

```r
x <- genRegion("chr10:112945000-113031000", flank = 0, cell = "OPC")
subset(x, type == "OPC contact")
plotRegion(x)
```

The human fetal OPC tracks show open chromatin, low-methylated regions and contact bins near TCF7L2. Use `subset(x, type == "OPC LMR")` to extract the low-methylated intervals. Set `cpg = TRUE` to inspect individual sites. Pass a gene symbol to query a gene locus, or give a data frame of BED peaks with `bed = TRUE`. [CpG query setup](https://reedliu.github.io/genekitr/reference.html#genregion)

```r
listBiosamples(source = "region", org = "mouse")
m <- genRegion("Tcf7l2", org = "mouse", stage = c("E11.5", "E16.5", "P0"))
plotRegion(m)
```

The mouse plot aligns bulk forebrain ATAC peaks across the selected stages. Set `region = "forebrain"` to see all seven stages. [Online function guide](https://reedliu.github.io/genekitr/reference.html#genregion)

#### Prioritize candidate target genes for a regulatory element

```r
links <- genLink(x)
summary(links)
subset(links, element == "EH38E2925636",
       select = c(gene, priority, priority_gencode, tss_sensitive))
plotLink(links, element = "EH38E2925636", annotation = "gencode")
```

Use the human fetal OPC locus `x` from the example above. TCF7L2 ranks first with RefSeq. It ties with the nearby lncRNA when the GENCODE TSS places both candidates in the same contact bin. Use `basis_changed` in the summary to see which elements switch between contact and distance as the basis for first rank. [Online function guide](https://reedliu.github.io/genekitr/reference.html#genlink)

For a local contact track, import BEDPE pairs with `genRegion(contacts = pairs, contact_info = info)`. Use `genLink(locus, elements = "input", tested = outcomes)` to label the exact input peak with any supplied experimental outcomes. [K562 walkthrough](https://reedliu.github.io/genekitr/reference.html#check-candidates-against-experimental-readouts)

#### Look up expression for a gene list

Every `genExpr()` call returns a data frame. The default `output = "simple"` gives expression values and group labels. Use `output = "full"` for available group statistics such as quartiles and sample counts. The table includes developmental stage when the atlas measures it and the original ID when it differs from the reported gene. The console reports the source and expression unit.

```r
tissues <- genExpr("TFAP2A", atlas = "gtex")
head(tissues)
write.csv(tissues, "TFAP2A-gtex.csv", row.names = FALSE)

genExpr("TFAP2A", atlas = "gtex", output = "full")
```

Update earlier scripts that read `x$data` to request `output = "full"` and use the returned table directly.

With no atlas specified for human, `genExpr("TFAP2A")` uses Toil. It returns one row per cancer with donor medians for TCGA tumor, TCGA adjacent normal and the corresponding GTEx normal tissue. The values use the same Toil `log2(TPM + 0.001)` scale as `plotExpr()`. An unavailable group is shown as `NA`.

```r
genExpr("TFAP2A")
genExpr(c("TFAP2A", "SFTPC"), study = c("LUAD", "LUSC"))
```

**Where is the gene most strongly expressed?** Paste human gene symbols or Ensembl IDs. Use GTEx for normal tissues, HPA Immune Cell for blood immune populations, and HPA Single Cell Type for a wider set of cell types.

```r
x <- genExpr("FOXP3, EPCAM", atlas = c("gtex", "immune", "cell"))
subset(x, gene == "FOXP3" & atlas == "immune")
genExpr("FOXP3, EPCAM", atlas = c("gtex", "immune", "cell"), output = "top")
```

`output = "top"` shows the first three ranks with positive expression for each gene and atlas. Compare `groups_at_half_peak` with `groups_measured` to see how broadly high expression occurs in that reference. For example, FOXP3 peaks in testis in GTEx bulk tissues, T cells in HPA Single Cell Type, and regulatory T cells in the HPA Immune Cell reference. Filter by `atlas` to read each source on its own scale. [HPA Single Cell Type data](https://www.proteinatlas.org/humanproteome/single+cell/single+cell+type/data)

**Does activation change expression in T cells?** DICE reports mean expression across 15 immune cell types and conditions. For IL2RA, the reported mean rises from about 36 to 2,408 TPM in naive CD4 T cells after activation. `activation` shows the two group means, their difference and their ratio when the resting mean is positive. These are comparisons of published group means. [DICE expression downloads](https://dice-database.org/downloads)

```r
genExpr("IL2RA", atlas = "dice", output = "activation")
```

**When and where is a gene expressed in the developing brain?** BrainSpan gives median RPKM for each human brain region (`group`) and developmental age (`stage`). Use `full` to see how many samples and donors contribute to each row. [BrainSpan](https://www.brainspan.org/static/download.html)

```r
brain <- genExpr("MBP", atlas = "dev", output = "full")
unique(brain$stage)
head(brain)
```

**Which cell types express the gene in a fetal organ?** The human fetal atlas provides expression (CPM) and `detected_fraction`, the proportion of cells with detectable expression in each organ and cell-type group. `top` ranks cell types by CPM within each organ. In the fetal cerebrum, SPP1 ranks highest in microglia, with expression detected in about 72% of the cells in that group. Omit `tissue` to query all 15 organs. [Human Fetal Cell Atlas](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156793)

```r
genExpr("SPP1", atlas = "fetal", tissue = "Cerebrum", output = "top")
```

DICE and the fetal atlas download about 13 MB and 62 MB, respectively, on the first lookup and reuse local files after that. The fetal download contains published expression and detection summaries.

**Is the gene higher in tumor within the same cancer type?** The UCSC Xena TCGA Pan-Cancer Atlas covers 33 cancer types. Use `study` to focus on the cancers you are studying.

```r
genExpr("EPCAM", atlas = "tcga", study = c("LUAD", "LUSC", "THYM", "UVM"),
         output = "contrast")
```

In the current Xena release, LUAD has 58 donors with both sample types. EPCAM has a median within-donor difference of +1.44 on the published `log2(norm_value + 1)` scale. THYM has only two pairs, and `opposite_direction` flags that its paired and overall differences point in different directions. UVM has no solid tissue normal donors in this dataset, so its difference is missing.

`delta` subtracts the median of normal donors from the median of tumor donors. `paired_delta` is the median difference among donors with both sample types. Counts below ten flag sparse data. These are descriptive differences in bulk RNA expression. Use the HPA references to identify cell populations worth checking in your samples.

Use `output = "status"` to inspect gene-by-source availability and `output = "sources"` for reference links. Xena fetches only the requested genes. GTEx v8, HPA Immune Cell and HPA Single Cell Type first download approximately 7, 3 and 16 MB, respectively. BrainSpan typically downloads only the blocks for the requested genes. These lookups reuse validated local files. To use a cBioPortal expression profile, pass its full study ID, such as `"brca_tcga_pan_can_atlas_2018"`. Those profiles return group summaries in rows. [UCSC Xena TCGA Pan-Cancer Atlas](https://xenabrowser.net/datapages/?hub=https%3A%2F%2Fpancanatlas.xenahubs.net)

Use `output = "contrast"` for paired differences and donor counts. To open or export the expression medians, use the default Toil table.

```r
expression <- genExpr(c("CEACAM5", "SFTPC", "BRCA1"))
View(expression)
write.csv(expression, "toil-expression.csv", row.names = FALSE)
```

**Does the conclusion depend on which normal samples you use?** Select `atlas = "toil"` for three comparisons on the same Xena Toil RSEM matrix. `paired_delta` uses each patient's own normal sample, `delta` uses all TCGA solid tissue normals in the same cancer, and `gtex_delta` uses GTEx donors from the listed tissue. `direction` summarizes the signs of the available differences, and `comparisons` counts how many could be estimated. Read the magnitudes and donor counts alongside the direction. [Xena Toil data](https://xenabrowser.net/datapages/?dataset=TcgaTargetGtex_rsem_gene_tpm&host=https%3A%2F%2Ftoil.xenahubs.net)

```r
genes <- c("CEACAM5", "SFTPC")
x <- genExpr(genes, study = "LUAD", output = "full")
subset(x, sample_type %in% c("Primary Tumor", "Solid Tissue Normal", "Normal Tissue"),
       select = c(gene, cohort, sample_type, expression, q25, q75, n, donors))
comparisons <- genExpr(genes, study = "LUAD", output = "contrast")
comparisons[c("gene", "paired_delta", "delta", "gtex_delta", "direction")]
```

For LUAD, use the group medians and the middle 50% of sample values (`q25` to `q75`) to see how the groups differ. The published scale is `log2(TPM + 0.001)`.

| Gene | TCGA tumor (513 donors) | TCGA normal lung (59 donors) | GTEx normal lung (266 donors) |
| --- | ---: | ---: | ---: |
| CEACAM5 | 6.34 [3.69, 8.65] | 2.88 [1.27, 4.01] | 1.28 [−0.03, 2.50] |
| SFTPC | 8.41 [3.37, 10.93] | 16.06 [15.57, 16.25] | 12.42 [9.51, 14.53] |

CEACAM5 encodes CEA, a tumor-associated protein observed in a subset of lung adenocarcinomas. SFTPC is associated with type II alveolar cells. Among 58 paired TCGA donors, the median tumor-minus-normal difference is +3.55 for CEACAM5 and −6.97 for SFTPC. GTEx contributes 288 lung samples from 266 donors. The group table summarizes samples, and `contrast` uses donor-level medians. [CEACAM5 in lung cancer](https://doi.org/10.1016/j.jtocrr.2025.100943)

**Which genes distinguish the lung cancer subtypes in this cohort?** TTF-1 (encoded by NKX2-1) and Napsin A (encoded by NAPSA) are established immunohistochemical markers used in lung adenocarcinoma evaluation. At the RNA level, their median expression is higher in LUAD than in LUSC (6.26 vs. 1.02 for NKX2-1 and 9.99 vs. 5.17 for NAPSA). [IASLC pathology recommendations](https://doi.org/10.1016/j.jtho.2018.12.005)

```r
lung <- genExpr(c("NKX2-1", "NAPSA"), study = c("LUAD", "LUSC"))
lung[c("gene", "cancer", "tumor")]

comparisons <- genExpr(c("NKX2-1", "NAPSA"), study = "LUAD", output = "contrast")
comparisons[c("gene", "paired_delta", "delta", "gtex_delta", "direction")]
```

For NAPSA, the LUAD tumor-minus-normal difference is −1.12 for paired donors, −0.97 against all TCGA normal lung donors and +0.92 against GTEx lung. A gene can help distinguish tumor subtypes and still show different tumor-versus-normal trends across reference cohorts. EGFR and KRAS are established driver genes whose mutation status requires variant data. [TCGA LUAD study](https://doi.org/10.1038/nature13385)

The default mapping assigns 16 of 33 cancers a GTEx tissue reference. Some are organ-level proxies, such as cortex for glioma. THYM and UVM have no mapped GTEx tissue. Toil fetches selected genes and caches the phenotype and annotation tables.

**Plot the expression distributions.** `plotExpr()` defaults to Toil, all available cancer types, and all three sample groups. Use `atlas = "tcga"` for the batch-adjusted TCGA Pan-Cancer Atlas tumor and adjacent normal profiles. The x-axis shows the selected atlas's scale. Use `study` to select cancer types and `group` to select one or more sample groups.

```r
p <- plotExpr("TFAP2A")
ggplot2::ggsave("TFAP2A-pancancer.pdf", p, width = 183, height = 247,
                units = "mm", device = grDevices::pdf, useDingbats = FALSE)

plotExpr(c("TFAP2A", "SFTPC"), study = c("LUAD", "LUSC"),
         group = c("tumor", "gtex_normal"))

plotExpr("TFAP2A", study = c("LUAD", "LUSC"), atlas = "tcga")
```

Use `"tcga_normal"` for TCGA adjacent normal tissue. The violins use observations between the 2.5th and 97.5th percentiles. The median and interquartile range use all donor values. Groups with fewer than ten donors show each donor. The plot data are available as `p$data`.

#### Look up expression in mouse models

Set `org = "mouse"` and use one or more of `"tumor"`, `"dev"` and `"immune"`. Mouse queries default to `"immune"` when you omit `atlas`. You can also use `"tumor"` as an alias for human `"tcga"`.

```r
genExpr("Cd274", atlas = "tumor", org = "mouse", output = "top")
genExpr("Cd274", atlas = "tumor", study = "MC38", org = "mouse")

brain <- genExpr("Mbp", atlas = "dev", org = "mouse", output = "full")
unique(brain$stage)
subset(brain, stage == "P56" & region_acronym == "CB")

genExpr("Spp1", atlas = "immune", org = "mouse", output = "top")
```

- **Tumor models.** Compare `Cd274` at untreated baseline across 12 same-study syngeneic models. The full table keeps day 8 untreated and lenvatinib groups separate, and `n` reports the number of profiles. [GEO GSE281579](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE281579)
- **Brain development.** Look up sagittal in situ hybridization expression energy by age and Allen brain structure. `region_id` identifies the source anatomy, and `n` is the number of experiments with measurements. Read age and region together because atlas annotations vary by stage. [Allen Developing Mouse Brain Atlas](https://developingmouse.brain-map.org/)
- **Immune populations.** Find where `Spp1` is most strongly expressed among the 103 population labels in ImmGen's GENCODE vM25 count table. CPM uses the total counts in each sample, then the function summarizes replicates within each original population label. [GEO GSE109125](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE109125)

The mouse tumor matrix and ImmGen count table each download about 6 MB once. The Allen API returns data for the requested genes.

### Pro: analyze correlation and survival

Check whether two genes vary together in primary tumors from one TCGA cohort. Then use the same analysis with RNA and protein matched by sample in CPTAC.

```r
x <- genCor(c("CD274", "STAT1"), study = "LUAD")
x$summary
plotCor(x)

d <- genProt("CD274", study = "LUAD")
genCor(data = d, x = "rna", y = "protein")$summary
```

Use `by` to check a correlation separately in primary and metastatic tumors.

```r
d <- genMut("JAK1", study = "SKCM", expr = "CD274", meth = "cg02823866")
set.seed(247)
x <- genCor(data = d, x = "methylation_cg02823866", y = "expression_CD274",
            by = "sample_type")
plotCor(x)
```

If the paired table includes a numeric covariate such as tumor purity, use `adjust = "purity"`. Read the unadjusted and adjusted estimates on the same patients in `x$summary`. [Grouped correlation guide](https://reedliu.github.io/genekitr/reference.html#gencor)

Compare overall survival for lower and higher MKI67 RNA. The default cutoff is the cohort median. Read the continuous, unadjusted hazard ratio from `s$cox`.

```r
s <- genSurv("MKI67", study = "LUAD")
s$summary
s$cox
p <- plotSurv(s)
ggplot2::ggsave("MKI67-LUAD.pdf", p, width = 6.6, height = 5.4)
```

![Kaplan–Meier curves with confidence bands, censor marks and numbers at risk.](tcga-luad-survival.png)

Supply `data` to analyze your own paired measurements or patient follow-up. [Correlation guide](https://reedliu.github.io/genekitr/reference.html#gencor) · [Survival guide](https://reedliu.github.io/genekitr/reference.html#gensurv)

### Find upstream regulators

If the online service reports its monthly download limit, retry the same query after the quota resets.

Use `genReg()` to check upstream regulators and downstream expression responses. Human queries use GPSAdb, KnockTF and CollecTRI. Mouse queries use KnockTF and available TRRUST evidence.

```r
x <- genReg("TP53")
head(subset(x, direction == "upstream" & gene == "TP53"))
regEvidence(x, gene = "TP53", regulator = "TP53")
```

Use the responding gene and regulator to open the original evidence. [Online function guide](https://reedliu.github.io/genekitr/genreg.html)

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

## Open function help in RStudio

Use `help(package = "genekitr")` to find functions. Under See Also, select **Online function guide** to open the corresponding chapter. Open a function's help page to see what to supply, what each key result means, and a short example.

```r
?genExpr   # Get a table of gene expression across tissues or cohorts
?genGSEA    # Find the main results and read the direction of enrichment
?getPubmed  # Retrieve paper records, yearly counts, or an Excel export
```

### Updated function names in V2

Existing scripts can use the previous names. These examples use the current names.

| Previous name | Current name |
| --- | --- |
| `geneContext()` | `genContext()` |
| `as.enrichdat()` | `asEnrich()` |
| `expoSheet()` | `exportXlsx()` |
| `plot_theme()` | `plotTheme()` |
| `plotEnrichAdv()` | `plotUpDown()` |
| `importShinygo()` | `importShinyGO()` |
| `simGO()` | `simplifyGO()` |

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

Bring an existing `enrichGO()` object from clusterProfiler, or download a report from PANTHER or ShinyGO. Install `rio` for file import.

```r
# ego is your clusterProfiler enrichGO() result.
plotEnrich(head(importCP(ego, type = "go"), 10), plot_type = "dot")
plotEnrich(head(importPanther("panther.txt"), 10), plot_type = "dot", stats_metric = "qvalue")
plotEnrich(head(importShinyGO("shinygo.csv"), 10), plot_type = "dot", stats_metric = "qvalue")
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
| Customize a plot | Add `plotTheme(main_text_size = 10)` to an enrichment plot |
| Compare up- and downregulated pathways | `plotUpDown(up_ora, down_ora)` |
| Simplify redundant GO terms | `simplifyGO(go_results)` |
| Audit mapping or compare annotation releases in V2 | `auditId()`, `compareAnnotationVersions()` |
| Compare mapping tools against a labeled reference in V2 | `scoreId()`, `compareId()` |

[Package website](https://www.genekitr.fun/) · [Report an issue](https://github.com/reedliu/genekitr/issues)
