# Enrichment input diagnostics

An empty table or a shorter gene list than expected is a reason to check the input. Count how many genes you handed over, how many matched the pathway collection, and how many pathways still have enough measured members to test.

Have a CSV from differential expression? [Run ORA and GSEA on one DESeq2 or limma comparison](#from-a-deseq2-or-limma-csv-to-a-pathway-plot).

checkEnrich() is an opt-in diagnostic API. It does not run ORA/GSEA, perform
ID conversion, sort ranks, discard input rows, or change the existing analysis
functions. It runs offline.

## GSEA

If you have an expression results table, find the gene ID column and a score with a meaningful sign. In the R ranking, the names are the IDs and the numbers are the scores. R calls this a named vector.

Supply a named numeric vector sorted in decreasing order and explicitly describe
whether it includes all eligible tested genes. List length cannot establish
whether upstream significance filtering was applied.

~~~r
ranks <- c(A = 3, B = 1, C = -1, D = -2)
gs <- data.frame(term = c("T1", "T1", "T2", "T2"),
                 gene = c("A", "B", "C", "D"))
qc <- checkEnrich(
  ranks, method = "GSEA", geneset = gs,
  ranked_scope = "all_tested", min_gset_size = 1
)
qc$ready
qc$issues
qc$input_audit
qc$term_coverage
~~~

Missing identifiers, duplicate gene IDs, nonfinite scores, unsorted ranks and
constant rankings are error-level findings. Tied scores, one-sided statistics
and caller-declared significant-only ranks produce warnings. An unknown ranking
scope remains unassessed rather than being inferred.

## ORA

Use the genes eligible for selection in the experiment as the background.

~~~r
ora_qc <- checkEnrich(
  c("A", "C"), method = "ORA",
  universe = c("A", "B", "C", "D", "UNANNOTATED"),
  geneset = gs, min_gset_size = 1
)
ora_qc$summary
ora_qc$background_audit
ora_qc$term_coverage
~~~

<!-- ora-coverage-figure -->

A foreground gene outside the supplied background is an error. A missing
experimental background is a warning; with gene sets supplied, the diagnostic
uses their annotated union as the default population. Repeated foreground or
background IDs are disclosed, and coverage counts unique genes.

## Coverage and interpretation

- Use the same species and identifier namespace across input, universe and gene
  sets. Matching is exact and case-sensitive. Map IDs and resolve collisions
  explicitly before interpreting coverage.
- A geneset package collection can be passed directly via its $geneset table.
  For a data frame, the first column is the term and the second is the gene.
- Repeated term/gene pairs do not inflate term sizes.
- tested_size is the overlap with the effective background (ORA) or usable unique
  ranking IDs (GSEA). eligible_size applies the inclusive size bounds.
- input_overlap counts usable foreground IDs within that population.
- Missing identifiers and nonfinite scores are excluded only from coverage
  calculations; all original input rows remain in input_audit.
- Without gene sets, annotation coverage and term eligibility are unknown, not
  zero. Findings say that they were not checked.
- ready means no detected error-level findings. Review warnings and experimental
  design separately; it is not certification of validity or readiness of every
  downstream engine configuration.

There is no automatic hand-off to genORA()/genGSEA() yet. Diagnostics describe
the supplied IDs; the legacy functions may perform additional conversion.
Re-run diagnostics on the explicitly mapped IDs if conversion changes them.

## Trace mixed IDs through ORA

`genORA()` accepts a mix of symbols, Ensembl gene IDs, UniProt accessions and
Entrez IDs from the same species when the selected collection and annotation
support them. The foreground and any supplied background use the collection's
member ID type. Several input rows that resolve to the same gene count once per
group.

For published GO collections, a symbol outside the collection is checked
against the species reference for an alias or current name. The audit shows the
conversion, and unresolved or ambiguous IDs stay out of the analysis.

~~~r
gs <- geneset::getKEGG("hsa")
fit <- genORA(c("TP53", "P04637", "ENSG00000141510", "7157", "BRCA1"), gs,
              p_cutoff = 1, q_cutoff = 1)
fit[c("ID", "Description", "Count", "p.adjust", "geneID", "geneID_input")]
audit <- attr(fit, "id_mapping")
subset(audit, role == "foreground")
~~~

`geneID` contains the gene set member IDs that contributed to each reported
term. `geneID_input` lists their original input labels. The mapping table gives
one record per input row, including unmapped or ambiguous IDs and whether each
row was eligible under the effective background. Its `in_gene_set` column
indicates membership somewhere in the input collection.

To find the reported terms to which the original UniProt accession contributed,
look up its analysis ID in the saved mapping and match whole IDs in the hits.
This example uses a single foreground list. For grouped ORA, also match the
audit's `group` to the result's `Cluster`.

~~~r
mapped <- subset(audit, input_id == "P04637" & role == "foreground" & used)$gene_id
hit <- vapply(strsplit(fit$geneID, "/", fixed = TRUE),
              function(ids) any(ids %in% mapped), logical(1))
fit[hit, c("ID", "Description", "p.adjust", "geneID_input")]
~~~

Use `p.adjust` to assess enrichment of each returned pathway. This example
uses relaxed report cutoffs to display membership. Use
`pathwayGenes(fit, fit[[1L]][1L])` to inspect membership and contribution within
one returned pathway. Save the full object with `saveRDS(fit, "ora.rds")`, or
export the result and the mapping table to separate CSV files for sharing.

## From a single-cell DE table to pathway evidence

Pass the complete output of `cellDE()` directly to `cellEnrich(de, gs)` for ORA,
or use `cellEnrich(de, gs, method = "GSEA")` for ranked enrichment. The retained
coverage counts are checked against the number of rows in each group.
`prepareGSEA(de)` uses the standard signed `stat` column.

The [pseudobulk benchmark](BENCHMARKS.md#single-cell-pseudobulk) describes how
the edgeR, limma-voom and DESeq2 outputs were checked.

> **Why combine cells first?** A hundred photos of one person still give you one person. Pseudobulk adds up counts across cells of the same type within each sample, then compares the samples. If the experiment pairs samples from the same donor, keep that pairing in the analysis.

Supply a complete DE table with one row per tested gene and one group label
per cell type and contrast. Each group gets its own eligible population.
For an imported table, set `scope = "all_tested"` after verifying its coverage.
For Seurat, keep the tested genes above and below the significance cutoff.
For Scanpy, export all tested genes and keep the signed test statistic for GSEA.
Record any upstream filters that restrict which genes were tested.

~~~r
ref <- data.frame(gene_id = letters[1:5], symbol = LETTERS[1:5],
                  alias = c("OLD_A", "SHARED", "SHARED", "", ""))
de <- data.frame(
  gene_id = c("A", "OLD_A", "B", "SHARED", "D", "OLD_A", "B", "D", "E"),
  group = c(rep("NK", 5), rep("T", 4)),
  log2fc = c(2, 1, 1, 3, 0, 1, 0, 0, 2),
  p_adjust = c(.001, .03, .01, .001, .6, .03, .5, .6, .01)
)
gs <- data.frame(term = c("signal", "signal", "other", "other"),
                 gene = c("a", "b", "d", "e"))
x <- cellEnrich(de, gs, scope = "all_tested", id_reference = ref,
                    id_metadata = list(release = "synthetic-1"),
                    min_gset_size = 1, reference = "NK")
x$row_audit
x$background
x$comparison
subset(x$drivers, term_id == "signal")
genContext(x, "a")
exportEnrich(x, tempfile("cell-enrichment-"))
~~~

Both NK inputs for gene `a` are flagged as `duplicate_gene`. The T input
for the same gene is eligible. `SHARED` has two preferred mapping candidates,
so it contributes to neither the foreground nor the background. The
`signal` term is tested in both groups, with different contributing genes.
Use `genContext()` to inspect the observed DE statistics, row exclusions,
and candidate evidence for one gene. A difference in pathway significance
across groups needs a direct contrast to support a claim of cell-type specificity.

For a DE table with a signed statistic, set `method = "GSEA"` and use
`score_col` to name that column. Use IDs from the same species and namespace as
the gene sets. Supply `id_reference` to audit alias conversion. With canonical
input IDs, the audit records that the IDs were used as supplied.

The [PBMC walkthrough](cell-enrichment-pbmc.R) uses paired donor pseudobulk
profiles from the public GSE96583 dataset. It runs ORA and GSEA on the same
DE tables and verifies that linked genes match the original rows. The
packaged subset and GO terms make this a workflow example.

## Compare GSEA plots across groups

After saving a result from `compareGSEA()` as `fit`, display selected pathways or
trace the leading edge for one pathway. Both plots use the stored test
results. Grey cells indicate an unavailable test, and a dot in the NES view
marks significance under the recorded adjustment settings.

> **How do I read the sign of NES?** Picture all the genes in one long line. A positive score means a pathway's genes tend to bunch up near the front. A negative score puts them near the back. The normalized score helps you compare the strength of that pattern under the same settings. For statistical evidence, read the adjusted P value too.

```r
p <- plotGSEACompare(fit)
term <- fit$leading_edge$term_id[1L]
edge <- plotGSEACompare(fit, terms = term, type = "leading_edge")
ggplot2::ggsave("gsea-comparison.pdf", p, width = 180, height = 90, units = "mm")
```

Use `p$data` to recover the NES, adjusted P value and test status for each
cell. Choose gene IDs with `genes` to show the same set across comparisons.

## From a DESeq2 or limma CSV to a pathway plot

Start with the complete result for **one comparison**, including genes that did not pass your reporting cutoff. You need a gene ID column, a measure of how much expression changed, an adjusted P value, and a signed ranking statistic. The example works offline on the GitHub `v2.0.0` tag and the `v2` branch.

### Download the files

Save the [R template](../site/examples/guides/de-table-enrichment.R), the [demo gene sets](../site/examples/guides/de-example-sets.tsv), and either the [DESeq2-style CSV](../site/examples/guides/deseq2-example.csv) or the [limma-style CSV](../site/examples/guides/limma-example.csv) in the same folder. The files contain synthetic data with the same values under two layouts. In the R console, check that `file.exists("de-table-enrichment.R")` returns `TRUE`.

| Export | Gene IDs | Expression change | Gene adjusted P | Ranking score |
| --- | --- | --- | --- | --- |
| DESeq2 | First column, often an unnamed column saved from row names | `log2FoldChange` | `padj` | `stat` from the signed Wald test |
| limma | First column, or a named gene ID column | `logFC` | `adj.P.Val` | Moderated `t` from one comparison |

### Run your format

Pick one of the two calls below. Run the `source()` line first. The last two settings describe this teaching input and let the small pathway sets enter testing.

```r
source("de-table-enrichment.R")

# DESeq2 CSV with gene IDs in the first column
run_de_enrichment("deseq2-example.csv", "de-example-sets.tsv", "deseq2-run",
                  format = "deseq2", scope = "all_tested", id_col = 1L,
                  contrast = "treated_vs_control", organism = "synthetic",
                  id_type = "example labels", min_size = 5L)

# limma CSV with a gene_id column
run_de_enrichment("limma-example.csv", "de-example-sets.tsv", "limma-run",
                  format = "limma", scope = "all_tested", id_col = "gene_id",
                  contrast = "treated_vs_control", organism = "synthetic",
                  id_type = "example labels", min_size = 5L)
```

### Read the results and save your work

| Input rows | ORA background | Selected genes | GSEA ranking | Tested pathways in each run |
| ---: | ---: | ---: | ---: | ---: |
| 40 | 38 | 8 | 39 | 3 |

> **Why did ORA keep 38 genes and GSEA keep 39?** Imagine two forms with different required fields. ORA uses the adjusted P value and the expression change to decide whether a gene could join the shortlist. GSEA needs a signed score. One gene in the example has a score but no adjusted P value, so it can take a place in the ranking. The workbook records which rows were kept and why.

Open `enrichment.xlsx` in the new folder. Start with `inputs`, then use `ora_selection` and `gsea_ranking` to trace individual genes. In `ora_terms`, **Response A** has all eight hits. Open `ora.pdf` to compare its fold enrichment with other hit pathways. In `gsea.pdf`, Response A has positive NES and **Response B** has negative NES. To identify the genes that contributed, open `ora_hits` or `gsea_leading_edge`. Both plots show tested results without applying a significance filter to the displayed rows. Use the result tables to read adjusted P values and significance flags.

The `ora/` and `gsea/` folders contain the input used by each test, result tables and a replay script. To verify the limma GSEA example, run this command in the Terminal tab.

```sh
Rscript --vanilla limma-run/gsea/replay.R
```

### Replace the example with your own table

1. Use the complete export from one contrast and set `id_col` to the gene column. Keep gene IDs as text. Learn how to [resolve duplicate or ambiguous IDs](GENE_IDS.md#audit-against-a-local-reference) before testing.
2. Replace the TSV with two columns, `term_id` and `gene_id`, of matching species and ID type. Set `organism`, `id_type` and `annotation` to describe those inputs. Rename the output folder and use a pathway size range appropriate for your collection.
3. The example selects upregulated genes with gene adjusted P ≤ 0.05 for ORA. Change `direction` to `"down"` or `"both"` if appropriate. GSEA ranks the eligible genes with a signed score from one contrast. For limma, use that contrast's `t` column. For DESeq2, use the signed Wald `stat`. An F or likelihood-ratio statistic alone gives strength without direction.
4. Compare the printed input counts with what you expected. If you exported only significant rows or cannot confirm the table's scope, go back to the original results. If a plot is absent, check `status` in the terms sheet and the coverage and input files in the replay folder.

### Export the complete table

These examples start with fitted models. Here `dds` was fitted with DESeq2's Wald test, and `fit` is a limma model processed by `eBayes()`. Replace the example contrast names with yours. In limma, `number = Inf` requests all rows instead of the default top ten. [DESeq2 guide](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) · [limma manual](https://bioconductor.org/packages/release/bioc/manuals/limma/man/limma.pdf)

```r
# DESeq2, using fitted dds
de <- as.data.frame(DESeq2::results(dds, contrast = c("condition", "treated", "control")))
write.csv(de, "deseq2-results.csv")

# limma, using fitted fit
de <- limma::topTable(fit, coef = "treated_vs_control", number = Inf,
                      sort.by = "none", p.value = 1, lfc = 0)
write.csv(de, "limma-results.csv")
```
