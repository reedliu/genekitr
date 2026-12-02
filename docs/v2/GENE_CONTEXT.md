# Gene context in public datasets

Use a human gene symbol or Ensembl gene ID. Choose the public sources that
match your question.

```r
cancer <- geneContext("TP53", atlas = c("gtex", "tcga"),
                      study = "brca_tcga_pan_can_atlas_2018",
                      literature = "breast cancer")
cancer$atlas$gtex$data
cancer$atlas$tcga$summary
cancer$literature$summary

immune <- geneContext("FOXP3", atlas = "immune")
immune$atlas$immune$summary
immune$atlas$immune$data
```

| Source | Evidence | Scope |
|---|---|---|
| [GTEx Portal](https://gtexportal.org/home/) | Tissue median TPM and tissue ontology ID | GTEx v8, GENCODE v26 |
| [cBioPortal](https://www.cbioportal.org/) | Sample and patient identifiers, batch-normalized RNASeqV2 RSEM values and a cohort median | Selected TCGA PanCancer Atlas study and expression profile |
| [Human Protein Atlas](https://www.proteinatlas.org/humanproteome/immune+cell) | Blood-cell specificity, detection distribution and nTPM for reported enriched cell types | Human Blood Atlas |

The source tables retain their own measurement units and specimen definitions.
Use a matched design and compatible expression processing for tumor versus
normal comparisons. A Blood Atlas classification can be available when the
source has no cell-specific values to report. Each requested atlas returns
its source, dataset, retrieval time and lookup status.

To keep your differential expression and pathway evidence in the same
result, supply a human `cellEnrichment()` result as `fit` and use its exact
canonical ID. Use symbols or Ensembl IDs to link GTEx and the Blood Atlas.

## Literature by disease or model

```r
papers <- getPubmed("TP53", c("glioblastoma", "organoid"),
                    num = 20, evidence = TRUE, sort = "cited")
papers$TP53$summary
papers$TP53$papers
papers$TP53$query
```

Every context phrase must match a title or abstract. Use `aliases` for
verified names referring to the same gene. To count publications in a
defined subset, supply `publication_type` or `journal_issn`. A query can, for
example, return the total for a disease, the count indexed as clinical trials,
and individual PMID links. Citation counts show attention. Use the article
metadata and abstracts to check the model, design and findings. The summary
includes total hits independently of the number of rows retrieved. Failed
supplementary counts appear as missing values with an explanation in
`count_errors`.

Example validation used GTEx v8, TCGA breast cancer and the Blood Atlas.
ICGC cancer cohorts and developmental references are subsequent additions.
