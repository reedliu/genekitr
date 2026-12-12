# Score pathways in individual samples

Use `pathwayScore()` to compare pathway-level expression patterns across
samples. It takes a feature-by-sample matrix and returns a pathway-by-sample
matrix. Use the study design to test treatment or disease associations with
the resulting scores.

## Score pathways and check coverage

Prepare a consistently normalized expression or abundance matrix with feature
IDs as row names and sample IDs as column names. Use gene sets for the same
organism. Resolve missing values before scoring and record how you handled
them. For continuous data such as normalized log-counts per million, you can
specify `kcdf = "Gaussian"` with GSVA.

Install the optional scoring package once if your R library lacks GSVA.

~~~r
BiocManager::install("GSVA")
~~~

The example uses a small synthetic matrix. Replace it and the pathways with
your own matrix and a gene-set collection.

~~~r
library(genekitr)

expression <- matrix(
  c(1, 4, 7, 9, 3, 8, 6, 4, 2, 5, 7, 2),
  nrow = 4, dimnames = list(LETTERS[1:4], c("S1", "S2", "S3"))
)
pathways <- list(Set1 = c("A", "B"), Set2 = c("C", "D"))

fit <- pathwayScore(expression, pathways, kcdf = "Gaussian", min_size = 2)
round(fit$scores, 2)
fit$coverage
fit$row_audit
~~~

Set `method = "ssgsea"` to use ssGSEA. It ranks features within each sample,
and the GSVA package applies its default ssGSEA score normalization. Compare
scores from the same method, preprocessing and input matrix. A heatmap label
such as `Set1 (2/2)` shows two measured members out of two in the supplied set.

~~~r
p <- plotPathwayScore(fit)
ggplot2::ggsave("pathway-scores.pdf", p, width = 6, height = 3)
~~~

## Show within-pair differences

For a matched design, supply one row per pair with its identifier and the
reference and comparison sample IDs. The IDs must match the score matrix
columns. The heatmap centres the colour scale on zero and displays the
comparison score minus the reference score for each pair.

~~~r
pairs <- data.frame(pair = "Donor 1", reference = "S1", comparison = "S2")
p <- plotPathwayScore(fit, pairs = pairs)
ggplot2::ggsave("paired-pathway-scores.pdf", p, width = 180, height = 85, units = "mm")
~~~

## Score protein abundance

For UniProt accessions, supply `id_reference` with `uniprot` and `gene_id`
columns. The target `gene_id` column must match the ID namespace of your gene
set. Record the source and release in `id_metadata`. Review unresolved IDs
and duplicate target genes in `fit$mapping` and `fit$row_audit`. To score a
gene with several protein measurements, first summarize them using a documented
rule.

`fit$members` lists the members used for each pathway. Save the matrix, gene
set, mapping reference and code alongside the result. `fit$metadata` records
input hashes, scoring settings and the engine version.
