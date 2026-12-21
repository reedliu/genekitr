# Gene context in public datasets

Use human or mouse genes with the atlas and filters you would pass to
`genExpr()`. Each source includes its data, unit and lookup status.

```r
cancer <- genContext("TP53", atlas = c("gtex", "tcga"),
                      study = "brca_tcga_pan_can_atlas_2018",
                      literature = "breast cancer")
cancer$atlas$gtex$data
cancer$atlas$tcga$summary
cancer$literature$summary

immune <- genContext("FOXP3", atlas = "immune")
immune$atlas$immune$summary
immune$atlas$immune$data

brain <- genContext("TCF7L2", atlas = "dev", tissue = "occipital neocortex")
brain$atlas$dev$data[c("group", "stage", "expression", "donors")]

melanoma <- genContext("CD274", atlas = "tcga", study = "SKCM")
melanoma$atlas$tcga$data
```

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

The source tables retain their own measurement units and specimen definitions.
Use a matched design and compatible expression processing for tumor versus
normal comparisons. A Blood Atlas classification can be available when the
source has no cell-specific values to report. Each requested atlas returns
its source, dataset, retrieval time and lookup status.

To keep your differential expression and pathway evidence in the same
result, supply a human `cellEnrich()` result as `fit` and use its exact
canonical ID. Use symbols or Ensembl IDs to link GTEx and the Blood Atlas.

## Check cross-assay coverage for a gene

Check where CD274 has RNA, DNA methylation and copy-number values before
comparing samples by JAK1 variant status. The CPTAC query adds a separate
lung cancer RNA–protein analysis.

~~~r
variants <- genMut("JAK1", study = "SKCM", expr = "CD274",
                   meth = "cg02823866", cna = "CD274", classify = TRUE)
protein <- genProt("CD274", study = "LUAD")
x <- genContext("CD274", variants = variants, protein = protein)
x$evidence

genMutEffect(x$variants, "CD274")
genCor(data = x$protein, x = "rna", y = "protein")
~~~

`n` counts samples with all assays named in a row. `total` counts input
samples of that type. In mutation rows, a sample must have a reported
variant or a study record showing it was profiled. The CPTAC and TCGA
analyses use their own cohorts. If a methylation probe ID appears in the
summary, use its annotation to check the locus and interpret the beta value.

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
detail tables directly. With multiple inputs, use x$genes for gene details.
An ambiguous identifier appears in the mapping table with its candidates.

Use listBiosamples("liver", id = "FADS1") to find expression, eQTL and
protein catalogs. The call column gives an example for each match.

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
