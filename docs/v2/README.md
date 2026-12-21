# Genekitr 2.0 guides

Start with [installation](../../README.md#install) and the [offline quick start](../../README.md#quick-start). See the [2.0.0 release notes](../../NEWS.md) when upgrading from 1.x. Use `help("genekitr")` in R for the task index or `help(package = "genekitr")` for the full function reference.

## Workflows

Start with Basic for a lookup, one enrichment analysis or a standard figure. Use Pro to check which inputs were used, compare analyses, or review evidence from several sources. Both use the same installation.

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
| Which public datasets support a candidate? | Use `genContext()` to review source-level evidence and assay coverage. Use `genCohort()` or `genPrioritize()` to inspect paired tumor studies and assess sensitivity to cohort exclusions. [Gene context](GENE_CONTEXT.md) · [Paired cohort evidence](PRIORITY.md) |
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

For natural-language analysis and PubMed searches, use [genekitrAgent](https://github.com/reedliu/genekitrAgent).
