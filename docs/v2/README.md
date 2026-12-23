# Genekitr 2.0 guides

A pathway can lead back to its contributing genes and a variant to affected transcripts or protein sites. Follow one gene through an example, then choose the workflow that fits your data.

## Follow CD274 across datasets

Say `CD274` comes up in your analysis. A useful follow-up is to see which assays have measured it and which comparisons those samples can support.

1. **Identify the gene.** The NCBI Gene ID for human CD274 is `29126`. Use it to find the corresponding row in a table that lists gene numbers.
2. **Pair measurements from the same sample.** In 96 of 110 CPTAC lung adenocarcinoma tumors, both CD274 RNA and protein were measured. Each pair gives two readings from one sample.
3. **Save evidence from a second study.** The TCGA melanoma example groups samples by reported JAK1 variants and checks how many have CD274 RNA, DNA methylation and copy-number measurements. Save both studies in one workbook and keep their sample counts, units and sources with them.

::: {.example-figure}
![Each dot is one lung tumor sample. Read its CD274 RNA on the horizontal axis and its protein abundance on the vertical axis.](../site/examples/guides/cptac-cd274.svg){fig-alt="Paired CD274 RNA and protein in 96 CPTAC lung tumor samples."}
:::

> **What joins the records?** The gene ID lets you put studies about CD274 side by side. The sample ID pairs measurements from the same specimen.

<details class="result-details">
<summary>Code, downloads and sources</summary>

Download [the plotted measurements](../site/examples/guides/cptac-cd274.csv) to your R working directory to reproduce the result from all 96 pairs and draw the scatterplot.

```r
pairs <- read.csv("cptac-cd274.csv")
paired <- genekitr::genCor(data = pairs, x = "rna", y = "protein", method = "spearman")
paired$summary
genekitr::plotCor(paired)
```

- [Gene identifiers](GENE_IDS.md) · [NCBI Gene record for CD274](https://www.ncbi.nlm.nih.gov/gene/29126/)
- [CPTAC lung adenocarcinoma study](https://www.cbioportal.org/study/summary?id=luad_cptac_2020) · [Live query and coverage checks](GENE_CONTEXT.md#compare-rna-and-protein-in-the-same-samples) · [Export both studies to Excel](GENE_CONTEXT.md#check-cross-assay-coverage-for-a-gene)
- Use the GitHub `v2` branch for this page. [Choose an installation](https://reedliu.github.io/genekitr/quick-start.html#choose-a-build) · [Offline quick start](../../README.md#quick-start) · [Benchmarks](BENCHMARKS.md)

</details>

## Workflows

Start with Basic for a lookup, one enrichment analysis or a standard figure. Use Pro to check which inputs were used, compare analyses, or review evidence from several sources.

| Your starting point | What you can produce |
| --- | --- |
| A gene list or full ranked statistic | An ID and input audit, ORA or GSEA results, GO groups with original terms and extra hits, or a contrast-by-pathway comparison. [Enrichment](ENRICHMENT.md) |
| Single-cell counts or a complete DE table | Sample-level pseudobulk and cell-type DE, or enrichment directly from the DE table. Keep the pathway hits connected to their original contrasts and tested genes. [Single-cell evidence](INPUT_DIAGNOSTICS.md#from-a-single-cell-de-table-to-pathway-evidence) |
| Normalized RNA or protein by sample | A pathway-by-sample score matrix, measured gene coverage and paired score differences when samples have a pairing key. [GSVA and ssGSEA](PATHWAY_SCORES.md) |
| A gene, variant, or regulatory region | Source-linked expression and assay summaries, variant annotations, a protein model with mapped sites, or nearby and contact-linked candidate genes. [Gene evidence](GENE_CONTEXT.md) · [Variants and structure](STRUCTURE.md) |
| A public study or cohort code | Matched assays where the source shares sample IDs, or study-by-study effects and coverage for a candidate gene. [Same-sample assays](GENE_CONTEXT.md#check-cross-assay-coverage-for-a-gene) · [Paired GEO cohorts](PRIORITY.md) |

### Basic workflows

| Start with | What to check |
| --- | --- |
| `genInfo()` and `transId()` · [Gene identifiers](GENE_IDS.md) | Check the organism and ID type, then inspect any unmapped IDs. |
| `genExpr()` and `genProt()` · [Gene context](GENE_CONTEXT.md) | Check the tissue or cohort and the measurement units before interpreting a value. |
| `genORA()` or `genGSEA()` · [Pathway enrichment](ENRICHMENT.md) | Supply an eligible background for ORA or a named ranking for GSEA. Match the gene-set collection to the organism and IDs. |
| `plotEnrich()`, `plotGSEA()` and `exportXlsx()` · [Offline quick start](../../README.md#quick-start) | Inspect the plot alongside the result table and save the table for review. |

### Pro workflows

| Research question | Workflow and output |
| --- | --- |
| Which mappings should I carry forward? | Use `auditId()` to inspect competing matches or `genInfo(history = TRUE)` to trace retired NCBI Gene IDs. [Gene identifiers](GENE_IDS.md) |
| Which pathways and genes recur across contrasts? | Use `checkEnrich()` to check coverage, compare with `compareORA()` or `compareGSEA()`, and save inputs and results with `exportEnrich()`. [Input diagnostics](INPUT_DIAGNOSTICS.md) |
| Which original GO terms were grouped? | Use `simplifyEnrich()` to group terms and `viewGO()` to inspect the mapping from original terms to representatives. [Grouped terms](ENRICHMENT.md#find-a-go-term-after-simplification) |
| What changes in a cell type across samples? | Aggregate with `cellBulk()`, test with `cellDE()` and follow up with `cellEnrich()`. [Single-cell pathway evidence](INPUT_DIAGNOSTICS.md#from-a-single-cell-de-table-to-pathway-evidence) |
| How does pathway activity vary by sample? | Use `pathwayScore()` for GSVA or ssGSEA scores, then review coverage and plot contrasts with `plotPathwayScore()`. [Pathway scores](PATHWAY_SCORES.md) |
| Which public datasets measure a candidate? | Use `genContext()` to review source-level evidence and assay coverage. Use `genCohort()` or `genPrioritize()` to inspect paired tumor studies and assess sensitivity to cohort exclusions. [Gene context](GENE_CONTEXT.md) · [Paired cohort evidence](PRIORITY.md) |
| Where is a variant, and what regulatory evidence is available? | Inspect variant records with `genVariant()` and structure with `genStructure()`. For binding or perturbation evidence use `genBind()` or `genReg()`. [Structure and variants](STRUCTURE.md) · [Binding guide](../genbind.Rmd) · [Perturbation guide](../genreg.Rmd) |
| How do I connect gene, pathway and sample results in one figure? | Use `plotPanel()` for linked panels or `plotPathway()` to display a pathway across genes and samples. [Linked figures](PANELS.md) · [Pathway figures](COMPOSITE.md) |

### Compare two groups offline

This example uses tiny gene sets and one eligible background shared by both groups.

```r
library(genekitr)

sets <- data.frame(term = c("T1", "T1", "T2"),
                   gene = c("A", "B", "C"))
tested <- c("A", "B", "C", "D")
fit <- compareORA(list(group_a = c("A", "B"), group_b = c("B", "C")),
                  universe = tested, geneset = sets, min_gset_size = 1,
                  reference = "group_b")
fit$results
fit$comparison
exportEnrich(fit, dir = tempfile("ora-comparison-"))
```

Use `fit$results` to review term-level statistics and `fit$comparison` to inspect changes in term calls and contributing genes. To test whether the groups differ, fit a direct group-level test. [Enrichment guide](ENRICHMENT.md)

Start with T1 in the bar chart. Group A has two hits and Group B has one. The table of hit IDs tells you whether the two groups hit the same member. With real data, check that the groups used comparable backgrounds and cutoffs before interpreting the counts.

## Connect a result to its evidence

### From an enriched term to the measured genes

Keep the original analysis IDs. `pathwayGenes()` reports the membership and contribution for a term. `viewGO()` traces a GO representative to the original terms and their extra hits. After `cellEnrich()`, the driver table and row audit let you find the original cell type, contrast, and DE row for a selected gene. Use that gene to follow up expression, protein or regulatory evidence. [Enrichment](ENRICHMENT.md) · [Cell-type drivers](INPUT_DIAGNOSTICS.md#from-a-single-cell-de-table-to-pathway-evidence)

### Compare measurements within a cohort

For a supported CPTAC study, `genProt(rna = TRUE)` returns protein and RNA measured on the same samples. Use the complete RNA–protein pairs for `genCor()`. For TCGA PanCancer Atlas, `genMut()` can align mutation status with RNA expression, HM450 methylation, and GISTIC copy number where those columns are available. Check the measurement unit, sample type, and number of measured pairs before comparing. Use other atlases as separate lines of evidence, each with its own cohort and unit. [Worked RNA–protein example](GENE_CONTEXT.md#compare-rna-and-protein-in-the-same-samples) · [Assay coverage](GENE_CONTEXT.md#check-cross-assay-coverage-for-a-gene)

### Check whether a finding recurs across studies

The packaged GEO panel has 18 paired studies across six tissues. Use `genCohort()` to inspect per-study tumor-minus-non-tumor effects and `genPrioritize()` to review coverage, direction and sensitivity to an excluded study. For UAP1L1 in stomach tissue, all four point estimates are positive and two have a within-study adjusted P below 0.05. [Worked cohort example and figure](PRIORITY.md)

## Data sources

Use `listStudies()` and `listBiosamples()` to find the labels accepted by the source you want to query. For example, this lists the available CPTAC study codes and their cBioPortal identifiers.

```r
library(genekitr)
listStudies(source = "cptac")
```

- **Gene identifiers and annotation.** NCBI Gene history, Ensembl gene IDs, UniProt accessions and aliases, with row-level mapping decisions. [Gene identifiers](GENE_IDS.md)
- **Pathway collections.** Read a collection from geneset or supply your own gene-to-term mapping. Use Wang similarity for GO terms from species without an OrgDb. [Custom GO and gene sets](ENRICHMENT.md#go-analysis-without-a-species-orgdb)
- **Tissue and developmental expression.** GTEx tissue medians, BrainSpan developmental expression, Allen mouse brain data and Human Protein Atlas immune expression in their reported units. [Public gene expression](GENE_CONTEXT.md#compare-evidence-sources)
- **Cancer RNA, protein and DNA assays.** TCGA via cBioPortal and UCSC Xena, matched CPTAC RNA and protein, and HPA protein atlases. In TCGA, use available mutation, RNA, methylation and copy-number measurements from the same sample. [Cross-assay coverage](GENE_CONTEXT.md#check-cross-assay-coverage-for-a-gene)
- **Paired tumor and non-tumor expression.** Public GEO studies with one effect per measured gene and study, sample-pair counts and coverage. [Paired cohorts](PRIORITY.md)
- **GWAS and molecular QTLs.** GWAS Catalog associations, human GTEx eQTLs, and colocalization estimates reported by Open Targets. Use `genGwas()`, `genQtl()` and `genColoc()`.
- **Phenotypes, drugs and trials.** UK Biobank and FinnGen phenotype associations by rsID, Open Targets gene–disease and target–drug records, and registered trial outcomes by NCT number. [Phenotypes and trial records](STRUCTURE.md#does-a-clinical-record-refer-to-the-same-allele)
- **Variants, proteins and interactions.** Ensembl VEP and ClinVar allele records, UniProt features, InterPro domains, AlphaFold predictions, PDB mappings, and interaction evidence from IntAct and BioGRID. [Variants and structure](STRUCTURE.md) · `genPPI()`
- **Regulation and genomic context.** ChIP-Atlas binding, KnockTF and GPSAdb perturbations, and candidate-linked regions with genome assembly recorded. [Binding and regulation](../genbind.Rmd) · `genReg()`, `genRegion()`, `genLink()`

`genContext()` records the dataset, lookup status, unit and retrieval details for the atlases it queries. When you pass in variant, protein, regulatory or single-cell results, it keeps the corresponding detail tables. Use matching sample IDs for comparisons within a study and review scope, coverage and direction across studies.

## Build a figure that shows the underlying data

| Research question | Figure and input |
| --- | --- |
| Which genes drive interferon enrichment across groups? | `plotPanel()` aligns cross-group GSEA curves, hit locations and leading-edge values from the saved comparison. [Interferon response case](PANELS.md#is-enrichment-consistent-across-groups) |
| Which selected genes contribute to more than one term? | `plotPanel()` links ORA terms to overlapping genes and values from the original input matrix. [Linked ORA figure](PANELS.md#which-genes-contribute-to-several-terms) |
| Where do enzyme transcripts change across contrasts? | `plotPathway()` aligns log2 fold changes to reactions. `plotVolcano()` can show directional enrichment alongside DE results from the same contrast. [Pathway maps and volcano plots](COMPOSITE.md) |
| Do samples separate, and how does a gene relate to outcomes? | `plotPanel()` shows PCA with sample correlations, or a single-gene survival analysis with risk counts and a Cox estimate. [PCA and survival panels](PANELS.md) |
| Where do substitutions fall on a protein? | `plotStructure()` or `plotPanel()` connects a protein sequence, confidence, annotated sites and domains to the available structural evidence. [Protein evidence panel](PANELS.md#where-are-the-annotated-substitutions) |

The linked figure guides show R calls and their results together. Inspect `attr(p, "plot_data")` where documented to see the source rows, selected IDs, and intermediate values used in a figure. Save the ggplot-based panels with `ggplot2::ggsave()`. [Figure gallery](PANELS.md)

## Save and review your analysis

- Check ambiguity and retained input rows with `auditId()`, effective coverage with `checkEnrich()`, and measured pathway members with `pathwayScore()` before interpreting a result.
- Use `exportXlsx()` for review workbooks. A `genContext()` workbook includes mapping and evidence, source metadata and available detail tables.
- Use `exportEnrich()` for grouped ORA, grouped GSEA and `cellEnrich()`. Its archive includes tabular outputs, the saved analysis inputs and settings, a software manifest and a replay script.
- Inspect `genContext()`'s `problems` table for unavailable sources and use `retryContext()` to retry those atlas and PubMed requests.

Annotation and some public data are cached on first use. Workflow-specific dependencies are listed beside their examples. For upgrades see the [2.0.0 release notes](../../NEWS.md#upgrading-from-1x). Use `help("genekitr")` for the workflow index or `help(package = "genekitr")` for the installed reference. For natural-language analysis and PubMed search, see the [genekitrAgent companion package](https://github.com/reedliu/genekitrAgent).
