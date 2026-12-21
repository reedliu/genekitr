# Genekitr 2.0

<img src="docs/genekitr-hex.png" width="120" align="right" alt="Genekitr hex logo" />

Genekitr is an R package for converting gene identifiers, analyzing pathways and following up candidate genes using public molecular evidence. Results retain the gene IDs, inputs and data sources needed to review a finding.

This repository is the home of Genekitr 2.0. The R package name is `genekitr` and the release version is **2.0.0**. [What's new in 2.0.0](NEWS.md)

## Install

Install the tagged 2.0.0 release in a separate R project library if you need to reproduce analyses using Genekitr 1.x.

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("BiocParallel", "edgeR", "fgsea", "qvalue"),
                     ask = FALSE, update = FALSE)
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("reedliu/genekitr", ref = "v2.0.0",
                        dependencies = NA, upgrade = "never")
packageVersion("genekitr")
```

Individual workflows list their optional dependencies. Gene annotation and other public data may be downloaded and cached on first use.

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

| I want to | Start with |
| --- | --- |
| Convert gene IDs and verify a mapping | [Gene identifiers](docs/v2/GENE_IDS.md) |
| Test, compare or simplify pathway enrichment | [Pathway enrichment](docs/v2/ENRICHMENT.md) |
| Follow up a candidate using expression, protein and other gene-level evidence | [Gene context](docs/v2/GENE_CONTEXT.md) |
| Score pathways per sample or make linked figures | [Analysis and plotting guides](docs/v2/README.md#workflows) |

For input arguments, return values and examples in R, open `help("genekitr")` or `help("genORA", package = "genekitr")`. Use `help(package = "genekitr")` for the full reference.

## Feedback

Include a small example, `packageVersion("genekitr")` and `sessionInfo()` when reporting an issue. [Report an issue](https://github.com/reedliu/genekitr/issues) · [Release notes](NEWS.md) · [GPL-3 license](LICENSE.md)

## Citation

Liu, Y. & Li, G. Empowering biologists to decode omics data: the Genekitr R package and web server. *BMC Bioinformatics* **24**, 214 (2023). [DOI](https://doi.org/10.1186/s12859-023-05342-9)
