# Genekitr 2.0 guides

Start with [installation](../../README.md#install) and the [offline quick start](../../README.md#quick-start). See the [2.0.0 release notes](../../NEWS.md) when upgrading from 1.x. Use `help("genekitr")` in R for the task index or `help(package = "genekitr")` for the full function reference.

## Workflows

| Question | Functions and guide |
| --- | --- |
| Which identifiers map to my genes? | `transId()`, `genInfo()` and `auditId()`. [Gene identifiers](GENE_IDS.md) |
| Which pathways are enriched or differ across contrasts? | `genORA()`, `genGSEA()`, `compareORA()` and `compareGSEA()`. [Pathway enrichment](ENRICHMENT.md) |
| Which terms were grouped and where did a term go? | `simplifyEnrich()` and `viewGO()`. [Review grouped terms](ENRICHMENT.md#simplify-ora-and-gsea-results) |
| Can I trace enrichment to the input genes or compare sample-level cell-type results? | `checkEnrich()`, `cellBulk()`, `cellDE()` and `cellEnrich()`. [Input diagnostics and single-cell workflow](INPUT_DIAGNOSTICS.md) |
| Which public assays cover this candidate? | `genContext()`, `genExpr()`, `genProt()` and `exportXlsx()`. [Gene context](GENE_CONTEXT.md) |
| Does a tumor-expression change replicate across paired cohorts? | `genCohort()`, `genPrioritize()` and `plotPriority()`. [Paired cohort evidence](PRIORITY.md) |
| Where is a variant on a protein? | `genVariant()`, `genStructure()` and `plotStructure()`. [Structure and variants](STRUCTURE.md) |
| How does pathway activity vary by sample? | `pathwayScore()` and `plotPathwayScore()`. [Pathway scores](PATHWAY_SCORES.md) |
| How do I plot linked enrichment, expression or survival results? | `plotPanel()`, `plotGSEA()`, `plotPathway()` and `plotVolcano()`. [Linked panels](PANELS.md) · [Pathways across genes and samples](COMPOSITE.md) |
| How do I look for binding or perturbation evidence? | `genBind()` and `genReg()`. [Binding guide](../genbind.Rmd) · [Perturbation guide](../genreg.Rmd) |

For natural-language analysis and PubMed searches, use [genekitrAgent](https://github.com/reedliu/genekitrAgent).
