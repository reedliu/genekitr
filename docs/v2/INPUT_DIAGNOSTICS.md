# Enrichment input diagnostics

In Genekitr V2, `genORA()` and `genGSEA()` report gene-set overlap before
testing. ORA reports the effective background size. When the analysis converts
IDs, it also reports how many input IDs mapped.

Use `checkEnrichInput()` for an offline review of the original ranking or
foreground before analysis. It uses exact matching and preserves the input
rows for review.

## GSEA

Supply a named numeric vector sorted in decreasing order and explicitly describe
whether it includes all eligible tested genes. List length cannot establish
whether upstream significance filtering was applied.

~~~r
ranks <- c(A = 3, B = 1, C = -1, D = -2)
gs <- data.frame(term = c("T1", "T1", "T2", "T2"),
                 gene = c("A", "B", "C", "D"))
qc <- checkEnrichInput(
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
ora_qc <- checkEnrichInput(
  c("A", "C"), method = "ORA",
  universe = c("A", "B", "C", "D", "UNANNOTATED"),
  geneset = gs, min_gset_size = 1
)
ora_qc$summary
ora_qc$background_audit
ora_qc$term_coverage
~~~

A foreground gene outside the supplied background is an error. A missing
experimental background is a warning; with gene sets supplied, the diagnostic
uses their annotated union as the default population. Repeated foreground or
background IDs are disclosed, and coverage counts unique genes.

For the example above, the supplied background has five unique genes, while the
effective annotated background has four. An unannotated ID is not automatically
an unmapped ID, nor evidence of an absent biological response.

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

The console summary in `genORA()` and `genGSEA()` uses the IDs after any
conversion. To see per-gene and per-term coverage for those IDs, pass them
directly to `checkEnrichInput()`.

## From a single-cell DE table to pathway evidence

Supply a complete DE table with one row per tested gene and one group label
per cell type and contrast. Each group gets its own eligible population.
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
x <- cellEnrichment(de, gs, scope = "all_tested", id_reference = ref,
                    id_metadata = list(release = "synthetic-1"),
                    min_gset_size = 1, reference = "NK")
x$row_audit
x$background
x$comparison
subset(x$drivers, term_id == "signal")
geneContext(x, "a")
exportEnrichment(x, tempfile("cell-enrichment-"))
~~~

Both NK inputs for gene `a` are flagged as `duplicate_gene`. The T input
for the same gene is eligible. `SHARED` has two preferred mapping candidates,
so it contributes to neither the foreground nor the background. The
`signal` term is tested in both groups, with different contributing genes.
Use `geneContext()` to inspect the observed DE statistics, row exclusions,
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
