# genekitr

<img src="docs/genekitr-hex.png" width="120" align="right" alt="Genekitr hex logo" />

[![Project status: active](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active)
[![CRAN release version](https://www.r-pkg.org/badges/version/genekitr)](https://cran.r-project.org/package=genekitr)
[![V2 preview version](https://img.shields.io/badge/V2%20preview-1.3.0.9070-blue)](https://github.com/reedliu/genekitr/tree/feat/gene-context-evidence)
[![On CRAN for over five years](https://img.shields.io/badge/on%20CRAN-5%2B%20years-brightgreen)](https://cran.r-project.org/src/contrib/Archive/genekitr/)

[![Platforms: Linux, macOS and Windows](https://img.shields.io/badge/platforms-Linux%20%7C%20macOS%20%7C%20Windows-blue)](https://cran.r-project.org/web/checks/check_results_genekitr.html)
[![CRAN check status](https://badges.cranchecks.info/worst/genekitr.svg)](https://cran.r-project.org/web/checks/check_results_genekitr.html)
[![Codecov](https://codecov.io/gh/reedliu/genekitr/graph/badge.svg)](https://app.codecov.io/gh/reedliu/genekitr)

Genekitr helps you follow up candidate genes in R by linking pathway analysis with public multi-omics evidence you can trace to its source.

## Install and try

### Stable release from CRAN

```r
install.packages("genekitr")
```

If you are starting with a fresh R library, run the setup below. The CRAN release needs `clusterProfiler` from Bioconductor.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("clusterProfiler", ask = FALSE, update = FALSE)
install.packages("genekitr")
```

[Stable-release guide](https://www.genekitr.fun/)

### V2 preview from GitHub

V2 runs ORA in R and GSEA with `fgsea`. The task guides below use this preview. Use a separate R project library if you also work with the CRAN release.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("edgeR", "fgsea", "qvalue"), ask = FALSE, update = FALSE)
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("reedliu/genekitr", ref = "feat/gene-context-evidence", upgrade = "never")
```

### Try either installation

```r
library(genekitr)
transId(c("TP53", "BRCA1"), "entrez", org = "human")
```

Check your installation with `packageVersion("genekitr")`. Follow one gene list from ID conversion to enrichment and Excel export. [Quick Start](https://github.com/reedliu/genekitr/blob/master/docs/QUICK_START.md)

For natural-language analysis, model setup and PubMed searches, use the companion package [genekitrAgent](https://github.com/reedliu/genekitrAgent) with Genekitr 1.3.0.9059 or later.

## Basic

| Task | What you get |
| --- | --- |
| [Map IDs and look up genes](https://reedliu.github.io/genekitr/gene-ids.html) | Map symbols, aliases, Entrez, Ensembl and UniProt IDs, plus supported array probes. Look up the genes in GO or KEGG terms. |
| [Look up RNA expression](https://reedliu.github.io/genekitr/expression.html) | Expression by tissue, cell type or cohort, with plots for tumor and normal samples. |
| [Look up protein abundance](https://reedliu.github.io/genekitr/protein.html) | Tissue abundance, disease contrasts and paired RNA–protein plots where available. |
| [Look up variants and associations](https://reedliu.github.io/genekitr/variants.html) | Genetic evidence from human cohorts, dbSNP annotations, tissue eQTLs and published GWAS traits. |
| [Find upstream regulators and downstream responses](https://reedliu.github.io/genekitr/genreg.html) | Curated relationships and perturbation results, with links to the original experiments. |
| [Check binding near a gene](https://reedliu.github.io/genekitr/genbind.html) | ChIP-seq peaks near transcription start sites by biosample, with supporting experiment IDs. |
| [Review a candidate gene list](https://reedliu.github.io/genekitr/gene-evidence.html) | Resolved IDs, assay coverage and source-linked evidence tables you can export to Excel. |

### Which protein residue does an rsID affect?

The following example requires the development build **1.3.0.9069 or later** and internet access. Check that your installation exports `genVariant` before using it.

```r
library(genekitr)
"genVariant" %in% getNamespaceExports("genekitr")
v <- genVariant("rs1122444", protein = "Q3KQV9")
v$protein$transcript_matches
v$clinvar
plotStructure(v$protein)
```

For UAP1L1, one transcript places the substitution at residue 250 and another at 373. The displayed protein sequence supports P373S. Check the allele, transcript and ClinVar review before interpreting the plot.

[Follow the illustrated example](docs/v2/STRUCTURE.md) to start from a gene symbol, select an allele, export a figure or check cohort coverage.

## Pro

| Task | What you get |
| --- | --- |
| [Prioritize genes across paired tumors](docs/v2/PRIORITY.md) | Use genPrioritize() and plotPriority() to compare 18 GEO cohorts across six tissues, one tissue at a time. Inspect direction, coverage and sensitivity to study selection. |
| [Run and compare enrichment](https://reedliu.github.io/genekitr/enrichment.html) | ORA and GSEA tables, leading-edge genes and pathway comparisons across groups. Save a GSEA result to redraw its pathways. |
| [Score pathways by sample](docs/v2/PATHWAY_SCORES.md) | GSVA and ssGSEA scores, measured pathway members and a heatmap. |
| [Import and plot results](https://reedliu.github.io/genekitr/import-and-plot.html) | Enrichment plots from clusterProfiler, PANTHER or ShinyGO, plus volcano and overlap plots. |
| [Analyze single-cell data by sample](https://reedliu.github.io/genekitr/single-cell.html) | Sample-level pseudobulk counts, cell-type differential expression and pathway evidence. |
| [Test correlation in matched samples](https://reedliu.github.io/genekitr/correlation.html) | Gene or assay correlations, sample counts and plots you can compare before and after covariate adjustment. |
| [Analyze survival by gene expression](https://reedliu.github.io/genekitr/survival.html) | Kaplan–Meier curves, numbers at risk and Cox regression estimates. |
| [Compare tumor molecular profiles](https://reedliu.github.io/genekitr/tumor-profiles.html) | Sample-matched mutation, expression, methylation and copy-number data, plus group effect estimates. |
| [Inspect regulatory regions and candidate targets](https://reedliu.github.io/genekitr/regulatory-regions.html) | Accessibility, methylation and contact tracks, with a ranked list of candidate target genes. |

## Support

For a bug report, include a minimal example and the output of `sessionInfo()`. [Report an issue](https://github.com/GangLiLab/genekitr/issues) · [V2 changelog](https://github.com/reedliu/genekitr/blob/feat/gene-context-evidence/ChangeLog) · [GPL-3 license](LICENSE.md)

## Citation

Liu, Y. & Li, G. Empowering biologists to decode omics data: the Genekitr R package and web server. *BMC Bioinformatics* **24**, 214 (2023). [DOI](https://doi.org/10.1186/s12859-023-05342-9)
