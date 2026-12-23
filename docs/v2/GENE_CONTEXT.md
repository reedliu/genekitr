# Gene context in public datasets

A gene name is enough to get started. Look up TP53 in one atlas to see where it is expressed, or choose a study that measured both RNA and protein to see whether the two vary together. An atlas is a collection of measurements. Atlases may use different samples and units.

Start with a gene and decide whether to compare expression across atlases,
measure several assays on the same samples, or check a result across cohorts.
With `genContext()`, query the atlases you select or supply results from
`genMut()`, `genProt()`, `genLink()` or `cellEnrich()`. The evidence table
records the gene, source, scope and lookup status, and the detail tables
keep the measured units.

```r
library(genekitr)
cancer <- genContext("TP53", atlas = c("gtex", "tcga"),
                     study = "brca_tcga_pan_can_atlas_2018")
cancer$atlas$gtex$data
cancer$atlas$tcga$summary

immune <- genContext("FOXP3", atlas = "immune")
immune$atlas$immune$summary
immune$atlas$immune$data

brain <- genContext("TCF7L2", atlas = "dev", tissue = "occipital neocortex")
brain$atlas$dev$data[c("group", "stage", "expression", "donors")]

melanoma <- genContext("CD274", atlas = "tcga", study = "SKCM")
melanoma$atlas$tcga$data
```

## From a pathway to gene evidence

Use the [prepared R example](../site/examples/guides/pathway-context-example.rds) from the human cortical [GSE162170](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162170) dataset. It includes two cell-state comparisons against radial glia and four GO sets for the walkthrough. Ask whether OLIG2 contributed to the oligodendrocyte differentiation pathway, and check which ranking contained the gene.

```r
library(genekitr)
example <- readRDS("pathway-context-example.rds")
rankings <- prepareGSEA(example$de, ranked_scope = "all_tested")
fit <- compareGSEA(rankings, example$geneset)
focus <- genContext(fit, gene_id = "ENSG00000205927", term_id = "GO:0048709")
focus$pathway_genes[c("group", "in_analysis", "rank", "contributes")]
focus$pathway_results[c("group", "ranking_size", "NES", "p_adjust")]
```

| Comparison with radial glia | Ranking size | OLIG2 rank | OLIG2 in leading edge |
| --- | ---: | ---: | --- |
| mGPC/OPC | 13,171 | 68 | Yes |
| GluN2 | 14,569 | Outside the ranking | No |

> **Think of GSEA as reading a leaderboard.** A pathway can have many members. The leading edge is the portion of those members that drives the running score to its strongest point. If a gene never entered the ranking, the table shows that explicitly.

Passing `term_id` with an existing fit works for single ORA and GSEA as well as grouped results. Omit `gene_id` to collect the ORA hits or GSEA leading-edge genes from the selected groups. Use `group` to see just one comparison. Look at `analysis_ids` for the original input rows and identifiers.

The first call reads the analysis already in memory. Add an atlas to check independent expression evidence, then export the pathway and source tables together.

```r
evidence <- genContext(fit, gene_id = "ENSG00000205927", term_id = "GO:0048709",
                       atlas = "gtex")
evidence$evidence
exportXlsx(evidence, filename = "olig2-evidence.xlsx")
```

The workbook links the enrichment statistics and the original analysis ID to the source lookup. The GTEx rows describe tissue median TPM. Find any source issues in `evidence$problems` and retry an unavailable atlas with `retryContext(evidence, source = "gtex")`.

Successful GTEx v8 queries without a tissue filter are reused for 24 hours, including when you reopen R. The original retrieval time stays in the result and export. To fetch a fresh response for a run, set `options(genekitr.gtex_cache = FALSE)` and restore it to `TRUE` afterward.

## Compare expression within one atlas

Use the median TPM values in the GTEx result to compare the same expression
summary across categories. This example shows the six highest reported medians,
including cultured cell categories.

```r
library(genekitr)
tp53 <- genContext("TP53", atlas = "gtex")
tissues <- tp53$atlas$gtex$data
top <- head(tissues[order(-tissues$median_tpm, tissues$tissue), ], 6)
top[c("tissue", "median_tpm")]
```

<!-- gtex-figure -->

## Compare evidence sources

| Source | Evidence | Scope |
|---|---|---|
| [GTEx Portal](https://gtexportal.org/home/) | Tissue median TPM and tissue ontology ID | GTEx v8, GENCODE v26 |
| [cBioPortal](https://www.cbioportal.org/) | Sample and patient identifiers, batch-normalized RNASeqV2 RSEM values and a cohort median | Selected TCGA PanCancer Atlas study and expression profile |
| [Human Protein Atlas](https://www.proteinatlas.org/humanproteome/immune+cell) | Blood-cell specificity, detection distribution and nTPM for reported enriched cell types | Human Blood Atlas |
| [UCSC Xena](https://xenabrowser.net/) | Group expression summaries for the selected cancer code | TCGA Pan-Cancer Atlas or Toil |
| [BrainSpan](https://www.brainspan.org/) | Regional expression and developmental age | Human developmental brain |
| [Allen Brain Atlas](https://developingmouse.brain-map.org/) | Regional in situ hybridization expression energy | Mouse developmental brain |

Read each source in its reported measurement units and specimen definitions.
GTEx tissue medians describe tissue categories, while TCGA PanCancer Atlas
profiles can return sample-level measurements. A Human Protein Atlas immune
classification can be available when the source has no cell-specific values to
report. For tumor versus non-tumor comparisons, use compatible expression
processing and check the matching within the study.

## Compare RNA and protein in the same samples

Ask whether CD274 RNA and protein abundance move together within CPTAC lung
adenocarcinoma. Select the primary tumor samples and use the RNA–protein
pairs returned by `genProt()`.

~~~r
library(genekitr)
cd274 <- genProt(
  "CD274", study = "LUAD",
  rna = TRUE, condition = "tumor"
)
association <- genCor(
  data = cd274, x = "rna", y = "protein",
  method = "spearman"
)
association$summary
plotCor(association)
~~~

<!-- cptac-pairs-figure -->

> **Spearman 0.79 is about who ranks where.** Line up the same samples from low to high by RNA, then do it again by protein. Identical ranks would give +1. A value around 0.79 means samples near the top for RNA tend to rank high for protein too. The two measurements can use different units.

Pick one point in the scatterplot. Its two coordinates are two measurements from the same tumor sample. Both were available for 96 of the 110 samples, and those 96 are the ones drawn. Keep the tumor type and both counts when deciding if this evidence applies to your question.

To try the correlation offline, download [the plotted measurements](../site/examples/guides/cptac-cd274.csv) into your R working directory. The file contains the 96 complete pairs. Use the live query above when you also need sample IDs and study metadata.

```r
pairs <- read.csv("cptac-cd274.csv")
paired <- genekitr::genCor(data = pairs, x = "rna", y = "protein", method = "spearman")
paired$summary
genekitr::plotCor(paired)
```

With `genContext("CD274", protein = cd274)`, the CPTAC sample rows and assay
provenance can travel with the candidate's evidence record. Use
`listStudies(source = "cptac")` to find the study codes before changing cohorts.

## Check cross-assay coverage for a gene

Check where CD274 has RNA, DNA methylation and copy-number values before
comparing melanoma samples by JAK1 variant status. Pass in `cd274` from the
previous example to keep the separate CPTAC results in the evidence record.

~~~r
variants <- genMut("JAK1", study = "SKCM", expr = "CD274",
                   meth = "cg02823866", cna = "CD274", classify = TRUE)
x <- genContext("CD274", variants = variants, protein = cd274)
x$evidence

genMutEffect(x$variants, "CD274")
exportXlsx(x, filename = "cd274-evidence.xlsx")
~~~

`n` counts samples with all assays named in a row. `total` counts input
samples of that type. In mutation rows, a sample must have a reported
variant or a study record showing it was profiled. The CPTAC and TCGA
analyses use their own cohorts. If a methylation probe ID appears in the
summary, use its annotation to check the locus and interpret the beta value.

In the workbook, start with `evidence` for the measurement, cohort and available sample counts. Use the detail sheets to return to measurements from each study and `mapping` to check the resolved gene.

## Review and export a candidate list

~~~r
protein <- genProt(c("CD274", "B2M"), study = "LUSC")
x <- genContext(c("cd274", "29126", "B2M"), protein = protein)
x$mapping
x$evidence
exportXlsx(x, filename = "candidates.xlsx")
~~~

The spreadsheet includes the mapping decisions, evidence, available detail
tables and source information. The single-gene result still exposes its
detail tables directly. With multiple inputs, use `x$genes` for gene details.
An ambiguous identifier appears in the mapping table with its candidates.

To add your own single-cell results, pass a human `cellEnrich()` result as
`fit` and query the gene using the ID type used in that analysis. GTEx and
the Blood Atlas accept gene symbols and Ensembl IDs.

Use `listBiosamples("liver", id = "FADS1")` to find expression, eQTL and
protein catalogs. The `call` column gives an example for each match.

## Review a candidate target in the developing brain

~~~r
region <- genRegion("chr10:112945000-113031000", flank = 0, cell = "OPC")
links <- genLink(region)
x <- genContext("TCF7L2", links = links, atlas = "dev",
                tissue = "occipital neocortex")
x$evidence
x$regulatory$candidates
x$regulatory$gencode
x$regulatory$shared
x$regulatory$models
exportXlsx(x, filename = "TCF7L2-evidence.xlsx")
~~~

The contact row describes genomic coordinates in fetal OPCs. The RNA row
describes an independent brain tissue atlas. Read the two annotation
tables to see whether the contact can support more than one candidate.
The shared contact sheet gives the other gene and both contact intervals.
The model sheet records the original annotation labels and matching rule.
BrainSpan occipital neocortex contributes two ages with one donor each.
Use the donor counts to assess the coverage of the selected regions.

## Add literature to a gene context

Load the optional companion package `genekitrAgent` before setting `literature` in `genContext()`. See its [PubMed guide](https://github.com/reedliu/genekitrAgent/blob/main/docs/pubmed.md) for search terms, filters and exports.

~~~r
library(genekitrAgent)
x <- genekitr::genContext("TP53", literature = "breast cancer")
x$literature$summary
~~~
