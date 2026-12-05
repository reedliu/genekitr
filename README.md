<img src="https://github.com/GangLiLab/genekitr/assets/34302878/b7337c2c-076a-46e8-9777-b2dfb742d613" align="right" width="140" alt="Genekitr logo"/>

# genekitr

**Annotate genes, run pathway enrichment, make figures and export results in R.**

[![CRAN version](https://www.r-pkg.org/badges/version/genekitr)](https://cran.r-project.org/package=genekitr)

[**Quick Start**](https://github.com/reedliu/genekitr/blob/master/docs/QUICK_START.md) · [Stable release](https://github.com/reedliu/genekitr/blob/master/README.md) · [Benchmark protocol](docs/v2/ID_BENCHMARK.md) · [Report an issue](https://github.com/reedliu/genekitr/issues) · [**V2 Function Guide**](https://reedliu.github.io/genekitr/reference.html)

This branch contains the **Genekitr 2 preview**. Install it in a separate R project library if you also use the stable CRAN release.

## Try it in R

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("clusterProfiler", ask = FALSE, update = FALSE)
install.packages("remotes")
remotes::install_github("reedliu/genekitr", ref = "feat/gene-context-evidence", upgrade = "never")

library(genekitr)
transId(c("TP53", "BRCA1"), "entrez")
```

If a dependency download fails on macOS, restart R, set the CRAN mirror with `options(repos = c(CRAN = "https://cran.r-project.org"))`, and rerun the installation. Keep Bioconductor packages on the release for your R version.

## V2 preview features

**Basic** functions retrieve gene-level data, such as RNA expression with `genExpr()` and protein abundance with `genProt()`. **Pro** workflows use paired measurements or patient follow-up to answer a specific question.

| V2 preview task | What you get |
| --- | --- |
| [Resolve mixed IDs and expand GO or KEGG terms](https://github.com/reedliu/genekitr/blob/master/docs/QUICK_START.md#resolve-mixed-ids-and-expand-gene-sets) | Convert Ensembl IDs, Entrez IDs and aliases in one batch with V2 shared annotation. Get term-to-gene membership. |
| [Explain genes and pathways](https://github.com/reedliu/genekitr/blob/master/docs/QUICK_START.md#explain-genes-and-pathways-in-chinese) | Use `explainBio()` for a short Chinese explanation beside source annotations, enrichment statistics and contributing genes. |
| [Look up variants](https://github.com/reedliu/genekitr/blob/master/docs/QUICK_START.md#annotate-dbsnp-variants) | Get genomic positions, alleles and consequence terms for human or mouse dbSNP rsIDs. |
| [Check inputs and compare enrichment by cell type](https://github.com/reedliu/genekitr/blob/master/docs/QUICK_START.md#check-inputs-and-trace-cell-type-enrichment) | Inspect gene-set coverage, compare group-specific ORA or GSEA and trace contributing genes to the original DE rows. |
| [Analyze single-cell RNA-seq by sample](https://reedliu.github.io/genekitr/reference.html#cellbulk) | Use `cellBulk()` and `cellDE()` with Seurat or SingleCellExperiment, then trace pathway results with `cellEnrich()` and `genContext()`. |
| [Look up a gene in public expression atlases](https://github.com/reedliu/genekitr/blob/master/docs/QUICK_START.md#look-up-gene-context) | Retrieve human tissue, cancer cohort or immune-cell expression data from GTEx, TCGA or the Human Protein Atlas. |
| [Check which assays share samples](https://reedliu.github.io/genekitr/reference.html#check-cross-assay-coverage) | Use `genContext()` to count matched variants, RNA, methylation, copy number and protein by study and sample type. |
| [Look up gene expression in human and mouse](https://github.com/reedliu/genekitr/blob/master/docs/QUICK_START.md#look-up-expression-for-a-gene-list) | Use `genExpr()` to get a data frame of expression across tissues, cell types or cancer cohorts. Choose `output = "full"` for available group statistics. |
| [Plot genotype expression and tissue eQTLs](https://reedliu.github.io/genekitr/reference.html#plotqtl) | Use `genQtl()` and `plotQtl()` to visualize GTEx v8 expression by genotype, compare tissue eQTLs or show mouse BXD liver peaks. |
| [Find published trait associations](https://reedliu.github.io/genekitr/reference.html#plotgwas) | Use `genGwas()` to look up human rsIDs and `plotGwas()` to display the reported traits. |
| [Connect tumor mutations, RNA, methylation and copy number](https://reedliu.github.io/genekitr/reference.html#genmut) | Use `genMut()` to match TCGA measurements by sample. Use `plotMut()` to display mutation frequencies or matched RNA. |
| [Compare RNA and protein in the same samples](https://reedliu.github.io/genekitr/reference.html#genprot) | Use `genProt()` and `plotProt()` for normal tissue atlases, published cancer or 5xFAD contrasts, and paired RNA and protein in CPTAC cohorts. |
| [Test correlations and survival associations](https://reedliu.github.io/genekitr/reference.html#pro-analysis) | Use `genCor()` for two genes or two matched assays. Use `genSurv()` for Kaplan–Meier and Cox analysis, then `plotSurv()` to draw curves with censor marks and risk counts. |
| [Inspect a gene locus or peak](https://reedliu.github.io/genekitr/reference.html#genregion) | Use `genRegion()` and `plotRegion()` to inspect promoters, human ENCODE4 elements, fetal OPC contacts and DNA methylation, or mouse forebrain accessibility across seven stages. |
| [Prioritize candidate target genes](https://reedliu.github.io/genekitr/reference.html#genlink) | Use `genLink()` and `plotLink()` to compare RefSeq and GENCODE TSS rankings with reported fetal OPC contacts and inspect shared bins. |
| [Find tissue and cell names](https://reedliu.github.io/genekitr/reference.html#listbiosamples) | Use `listBiosamples()` to find labels for expression, eQTL, binding and perturbation queries. |
| [Query gene regulation](https://reedliu.github.io/genekitr/genreg.html) | Run `genReg(c("CDKN1A", "TP53"))` for upstream candidates and downstream responses. Use `regEvidence(x, "TP53", "JUN")` to view original studies and check for shared evidence. |
| [Check binding near a target gene](https://reedliu.github.io/genekitr/genbind.html) | Use `genBind()` to check ChIP-Atlas peaks within 1, 5 or 10 kb of a transcription start site and trace supporting experiments to BioProjects. |
| [Count and export PubMed papers](https://github.com/reedliu/genekitr/blob/master/docs/QUICK_START.md#count-and-export-pubmed-papers) | See counts by year, export a full search to Excel or build a search from a natural-language question using a local model. |

## Core workflows

| Task | What Genekitr helps you do |
| --- | --- |
| [Look up genes and convert IDs](https://github.com/reedliu/genekitr/blob/master/docs/QUICK_START.md#look-up-genes-and-convert-ids) | Get gene annotations and convert between symbols, aliases, Entrez, Ensembl, UniProt and supported human microarray probe IDs. |
| [Run enrichment and make figures](https://github.com/reedliu/genekitr/blob/master/docs/QUICK_START.md#run-and-plot-ora-and-gsea) | Run ORA on a selected gene list or GSEA on a full ranking. Plot enriched pathways, gene overlaps and differential expression. |
| [Plot results from other tools](https://github.com/reedliu/genekitr/blob/master/docs/QUICK_START.md#import-enrichment-results) | Import clusterProfiler, PANTHER or ShinyGO results and reuse the same plotting functions. |
| [Search papers](https://github.com/reedliu/genekitr/blob/master/docs/QUICK_START.md#search-papers-by-gene-and-topic) | Find articles about a gene in a disease, tissue or model. |
| [Export to Excel](https://github.com/reedliu/genekitr/blob/master/docs/QUICK_START.md#inspect-a-pathway-and-export-results) | Save multiple result tables in one workbook. |

## Citation

Liu, Y. & Li, G. Empowering biologists to decode omics data: the Genekitr R package and web server. *BMC Bioinformatics* **24**, 214 (2023). [DOI](https://doi.org/10.1186/s12859-023-05342-9)
