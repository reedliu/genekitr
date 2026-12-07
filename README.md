<img src="https://github.com/GangLiLab/genekitr/assets/34302878/b7337c2c-076a-46e8-9777-b2dfb742d613" align="right" width="140" alt="Genekitr logo"/>

# genekitr

**Annotate genes, run pathway enrichment, make figures and export results in R.**

[![CRAN version](https://www.r-pkg.org/badges/version/genekitr)](https://cran.r-project.org/package=genekitr)

[**Quick Start**](docs/QUICK_START.md) · [**V2 Function Guide**](https://reedliu.github.io/genekitr/reference.html) · [V2 preview branch](https://github.com/reedliu/genekitr/tree/feat/gene-context-evidence) · [Package website](https://www.genekitr.fun/) · [Report an issue](https://github.com/reedliu/genekitr/issues)

## What you can do with the stable release

| Task | What Genekitr helps you do |
| --- | --- |
| [Look up genes and convert IDs](docs/QUICK_START.md#look-up-genes-and-convert-ids) | Get gene annotations and convert between symbols, aliases, Entrez, Ensembl, UniProt and supported human microarray probe IDs. |
| [Run enrichment and make figures](docs/QUICK_START.md#run-and-plot-ora-and-gsea) | Run ORA on a selected gene list or GSEA on a full ranking. Plot enriched pathways, gene overlaps and differential expression. |
| [Plot results from other tools](docs/QUICK_START.md#import-enrichment-results) | Import clusterProfiler, PANTHER or ShinyGO results and reuse the same plotting functions. |
| [Search papers](docs/QUICK_START.md#search-papers-by-gene-and-topic) | Find articles about a gene in a disease, tissue or model. |
| [Export to Excel](docs/QUICK_START.md#inspect-a-pathway-and-export-results) | Save multiple result tables in one workbook. |

## Try it in R

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("clusterProfiler", ask = FALSE, update = FALSE)
install.packages("genekitr")

library(genekitr)
transId(c("TP53", "BRCA1"), "entrez", org = "human")
```

## Explore Genekitr 2

Genekitr 2 is in development. The online guide includes installation and examples for the GitHub preview. [Install the preview](https://reedliu.github.io/genekitr/reference.html#install-the-v2-preview)

**Basic** functions retrieve data about a gene, tissue or cohort. **Pro** workflows use those measurements to test an association or answer a specific research question.

| V2 preview task | What you get |
| --- | --- |
| [Resolve mixed IDs and expand GO or KEGG terms](https://reedliu.github.io/genekitr/reference.html#transid) | Convert Ensembl IDs, Entrez IDs and aliases in one batch with V2 shared annotation. Get term-to-gene membership. |
| [Explain genes and pathways](https://reedliu.github.io/genekitr/reference.html#explainbio) | Use `explainBio()` for a short Chinese explanation beside source annotations, enrichment statistics and contributing genes. |
| [Look up gene expression in human and mouse](https://reedliu.github.io/genekitr/reference.html#genexpr) | Use `genExpr()` to get a data frame of expression across tissues, cell types or cancer cohorts. Choose `output = "full"` for available group statistics. |
| [Analyze correlation and survival](https://reedliu.github.io/genekitr/reference.html#pro-analysis) | Use `genCor()` for two genes or matched assays. Use `genSurv()` for Kaplan–Meier and Cox analysis and `plotSurv()` for a figure with censor marks and an at-risk table. |
| [Find upstream regulators](https://reedliu.github.io/genekitr/reference.html#genreg) | Use `genReg()` to compare curated human CollecTRI regulation with GPSAdb perturbation data. |
| [Prioritize candidate target genes](https://reedliu.github.io/genekitr/reference.html#genlink) | Use `genLink()` and `plotLink()` to compare RefSeq and GENCODE TSS rankings with reported fetal OPC contacts and inspect shared bins. |
| [Look up variants](https://reedliu.github.io/genekitr/reference.html#annotatesnp) | Get genomic positions, alleles and consequence terms for human or mouse dbSNP rsIDs. |
| [Check inputs and compare enrichment by cell type](https://reedliu.github.io/genekitr/reference.html#checkenrich) | Inspect gene-set coverage, compare group-specific ORA or GSEA and trace contributing genes to the original DE rows. |
| [Analyze single-cell RNA-seq by sample](https://reedliu.github.io/genekitr/reference.html#cellbulk) | Use `cellBulk()` and `cellDE()` with Seurat or SingleCellExperiment, then trace pathway results with `cellEnrich()` and `genContext()`. |
| [Look up a gene in public expression atlases](https://reedliu.github.io/genekitr/reference.html#gencontext) | Retrieve human tissue, cancer cohort or immune-cell expression data from GTEx, TCGA or the Human Protein Atlas. |
| [Check which assays share samples](https://reedliu.github.io/genekitr/reference.html#check-cross-assay-coverage) | Use `genContext()` to count matched variants, RNA, methylation, copy number and protein by study and sample type. |
| [Count and export PubMed papers](https://reedliu.github.io/genekitr/reference.html#getpubmed) | See counts by year, export a full search to Excel or build a search from a natural-language question using a local model. |
| [Review and export a candidate list](https://reedliu.github.io/genekitr/reference.html#batch-gene-context) | Resolve mixed IDs, review assay coverage and export evidence with its sources. |

## Citation

Liu, Y. & Li, G. Empowering biologists to decode omics data: the Genekitr R package and web server. *BMC Bioinformatics* **24**, 214 (2023). [DOI](https://doi.org/10.1186/s12859-023-05342-9)
