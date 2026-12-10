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

## Single-cell use

The same diagnostic can be applied to each cell-type/contrast ranking or ORA
foreground. Cell-type-specific tested genes can be supplied as backgrounds.
The current increment does not itself perform batch comparison, donor-level
inference, cell composition analysis or cell-type specificity testing.
