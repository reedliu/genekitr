# Genekitr 2.0

<img src="docs/genekitr-hex.png" width="120" align="right" alt="Genekitr hex logo" />

[![CRAN version](https://www.r-pkg.org/badges/version/genekitr)](https://cran.r-project.org/package=genekitr)
[![GitHub 2.x release](https://img.shields.io/github/v/release/reedliu/genekitr?filter=v2.*&label=GitHub%20release&color=brightgreen)](https://github.com/reedliu/genekitr/releases)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/genekitr?color=orange)](https://cran.r-project.org/package=genekitr)
[![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-blue.svg)](https://lifecycle.r-lib.org/articles/stages.html)

Genekitr is a gene-centered R toolkit for connecting evidence across omics and public datasets. Start with a gene, a pathway result, a variant, a regulatory region, or a set of samples. Resolve the gene IDs, then trace the evidence you need across RNA expression, proteins, DNA alterations, regulation, and cohorts. Keep the source, measurement units, and sample coverage with each result.

This repository is the home of Genekitr 2.0. The R package name is `genekitr` and the release version is **2.0.0**. [What's new in 2.0.0](NEWS.md)

[User guide](https://reedliu.github.io/genekitr/) · [中文指南](https://reedliu.github.io/genekitr/zh/) · [Basic workflows](#basic-workflows) · [Pro workflows](#pro-workflows) · [Data sources](https://reedliu.github.io/genekitr/workflows.html#data-sources) · [Figure gallery](https://reedliu.github.io/genekitr/linked-figures.html) · [Benchmarks](https://reedliu.github.io/genekitr/benchmarks.html)

## What you can do with Genekitr

- **Follow up a candidate across assays.** Compare RNA with protein in matched CPTAC samples. Look at RNA, DNA methylation and copy number alongside mutation status in TCGA. Check a candidate's expression in GTEx, BrainSpan, or paired GEO studies. [Same-sample RNA–protein example](https://reedliu.github.io/genekitr/gene-evidence.html#compare-rna-and-protein-in-the-same-samples) · [Paired cohorts](docs/v2/PRIORITY.md)
- **Explain a pathway result.** Audit gene ID mappings, run ORA or GSEA, compare contrasts, score pathways in individual samples with GSVA or ssGSEA, and trace GO groups back to the original terms and genes. [Enrichment](docs/v2/ENRICHMENT.md) · [Pathway scores](docs/v2/PATHWAY_SCORES.md)
- **Trace a variant or regulatory hypothesis.** Connect public GWAS and QTL reports to variant annotations, inspect protein domains and structures, or look up binding data and perturbation responses. [Variants and protein structures](docs/v2/STRUCTURE.md) · [Regulatory evidence](https://reedliu.github.io/genekitr/regulation.html)
- **Build figures that show the data behind a result.** Align enrichment curves with leading-edge genes, map expression changes onto biochemical reactions, or show directional enrichment alongside a volcano plot. Save figures, review tables in Excel, and archive grouped enrichment with its inputs and replay script. [Linked figures](docs/v2/PANELS.md) · [Pathway maps](docs/v2/COMPOSITE.md)

[Follow CD274 from a gene ID to an evidence workbook](docs/v2/README.md#follow-cd274-across-datasets). The walkthrough compares RNA and protein within CPTAC lung tumors, then adds RNA, methylation and copy-number coverage from a separate TCGA melanoma cohort.

## Install

Open a fresh R session and run the block below. It installs the GitHub release used in this guide and prints its version. `install.packages("genekitr")` installs the version currently on CRAN.

```r
local({
  previous <- options(repos = c(CRAN = "https://cloud.r-project.org"))
  on.exit(options(previous))
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install(c("BiocParallel", "edgeR", "fgsea", "qvalue"),
                       ask = FALSE, update = FALSE)
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
  remotes::install_github("reedliu/genekitr", ref = "v2.0.0",
                          dependencies = NA, upgrade = "never")
})
packageVersion("genekitr")
```

When the last line prints `2.0.0`, continue to the [offline example](#quick-start). To rerun an analysis made with 1.x, keep a separate R project library for that version. If a dependency download is interrupted, rerun the installation block. It reuses packages that are already installed.

Start with the required packages for the release you install. Optional packages can be added when you need a workflow.

| Workflow | Package to add when needed |
| --- | --- |
| Pseudobulk differential expression with `cellDE()` | Install `edgeR` with `BiocManager::install("edgeR")`. The GitHub tag in the installation block already includes this step. |
| GSVA or ssGSEA per-sample pathway scores | Install `GSVA` with `BiocManager::install("GSVA")`. |
| Enrichment network plots | Install `ggraph` and `ggnewscale` with `install.packages(c("ggraph", "ggnewscale"))`. |

The offline quick start can run as soon as the package installation finishes. Gene annotation and other public data may be downloaded and cached on first use.

For published Genekitr annotation and BrainSpan index files, downloads can switch between the OSS acceleration address and the Shenzhen endpoint. ID conversion downloads the mapping first. Genekitr fetches the detailed gene records when you request them, and verifies each file before reusing its local copy. Versioned GEO and regulatory example files also have a CDN route. Live queries such as GTEx still depend on the original service when a fresh response is needed.

When upgrading from 1.x, review the enrichment engines, settings and annotation versions before comparing results. The PubMed function is available as `genekitrAgent::getPubmed()`. [Upgrade notes](NEWS.md#upgrading-from-1x)

## Quick start

Run over-representation analysis (ORA) with three example genes and small synthetic pathways. This example works offline after installation.

```r
library(genekitr)

gs <- list(
  geneset = data.frame(
    term = rep(c("Top", "Also", "Zero"), each = 4),
    gene = letters[c(1:4, 3:6, 7:10)]
  ),
  geneset_name = data.frame(
    term = c("Top", "Also", "Zero"),
    name = c("First pathway", "Second pathway", "Third pathway")
  ),
  organism = "custom",
  type = "custom"
)

ora <- genORA(c("a", "b", "c"), gs, universe = letters[1:10],
              min_gset_size = 2, p_cutoff = 1, q_cutoff = 1)
ora[c("Description", "Count", "p.adjust")]
plotEnrich(ora, plot_type = "dot")
exportXlsx(ora, filename = file.path(tempdir(), "ora.xlsx"))
```

The two reported pathways contain three hits and one hit, respectively. The example uses permissive cutoffs so both rows are visible. For your own gene list, use the genes eligible for selection as the background and choose a gene-set collection that matches the organism and ID type. [Enrichment guide](docs/v2/ENRICHMENT.md)

## Find a workflow

Both paths use the same `genekitr` package. Start with Basic for a single lookup or analysis. Use Pro when you need to audit inputs, compare groups, or bring several kinds of evidence together.

### Basic workflows

| I want to | Start with |
| --- | --- |
| Look up a gene or convert IDs | `genInfo()` and `transId()` · [Gene identifiers](docs/v2/GENE_IDS.md) |
| Look up expression or protein abundance | `genExpr()` and `genProt()` · [Gene context](docs/v2/GENE_CONTEXT.md) |
| Test pathways from a selected gene list or ranked statistics | `genORA()` and `genGSEA()` · [Pathway enrichment](docs/v2/ENRICHMENT.md) |
| Plot enrichment and export results to Excel | `plotEnrich()`, `plotGSEA()` and `exportXlsx()` · [Quick start](#quick-start) |

### Pro workflows

| I want to | Start with |
| --- | --- |
| Review ambiguous mappings and trace retired gene IDs | `auditId()` and `genInfo(history = TRUE)` · [Mapping audit](docs/v2/GENE_IDS.md) |
| Compare enrichment across groups and keep a rerunnable record | `checkEnrich()`, `compareORA()`, `compareGSEA()` and `exportEnrich()` · [Compare two groups](docs/v2/README.md#compare-two-groups-offline) |
| Reduce redundant GO terms and recover the original terms | `simplifyEnrich()` and `viewGO()` · [Review grouped terms](docs/v2/ENRICHMENT.md#find-a-go-term-after-simplification) |
| Go from single-cell counts to sample-level enrichment | `cellBulk()`, `cellDE()` and `cellEnrich()` · [Pseudobulk and enrichment](docs/v2/INPUT_DIAGNOSTICS.md#from-a-single-cell-de-table-to-pathway-evidence) |
| Score pathways in individual samples | `pathwayScore()` and `plotPathwayScore()` · [Pathway scores](docs/v2/PATHWAY_SCORES.md) |
| Combine evidence for a gene and compare paired tumor cohorts | `genContext()`, `genCohort()` and `genPrioritize()` · [Gene context](docs/v2/GENE_CONTEXT.md) · [Paired cohort evidence](docs/v2/PRIORITY.md) |
| Inspect variants, protein structures and regulatory evidence | `genVariant()`, `genStructure()`, `genBind()` and `genReg()` · [Structure and variants](docs/v2/STRUCTURE.md) · [Regulation](docs/genreg.Rmd) |
| Build figures that connect genes, pathways and samples | `plotPanel()` and `plotPathway()` · [Linked figures](docs/v2/PANELS.md) · [Pathway figures](docs/v2/COMPOSITE.md) |

Use `help("genekitr")` for the R workflow index and `help(package = "genekitr")` for the complete reference. The [workflow guide](docs/v2/README.md#workflows) explains what to check as you move from input to result.

## Feedback

Include a small example, `packageVersion("genekitr")` and `sessionInfo()` when reporting an issue. [Report an issue](https://github.com/reedliu/genekitr/issues) · [Release notes](NEWS.md) · [GPL-3 license](LICENSE.md)

## Author

[Yunze Liu](https://www.jieandze1314.com/)

[![Follow on WeChat](https://img.shields.io/badge/follow%20me%20on-WeChat-orange.svg)](https://www.jieandze1314.com/#about) Search for **生信星球 (Bioinfoplanet)** on WeChat.

## Citation

If you use Genekitr in your research, please cite the package paper.

Liu, Y. & Li, G. Empowering biologists to decode omics data: the Genekitr R package and web server. *BMC Bioinformatics* **24**, 214 (2023). [DOI](https://doi.org/10.1186/s12859-023-05342-9)
