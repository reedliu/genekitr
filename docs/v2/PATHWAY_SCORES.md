# Score pathways in individual samples

Suppose you have ten samples and want to see where immune-related genes tend to be more active. Turn the measurements of the genes in each pathway into one score per sample, then line up those scores in a heatmap. The scores help you compare samples within the same study.

Use `pathwayScore()` to compare pathway-level expression patterns across
samples. It takes a feature-by-sample matrix and returns a pathway-by-sample
matrix. Use the study design to test treatment or disease associations with
the resulting scores.

## Score pathways and check coverage

Start by reading one row and one column of your input. A row should be a gene or protein, and a column should be one sample. If a pathway is missing from the scores, open the coverage table and compare its total members with the number actually measured.

Prepare a consistently normalized expression or abundance matrix with feature
IDs as row names and sample IDs as column names. Use gene sets for the same
organism. Resolve missing values before scoring and record how you handled
them. For continuous data such as normalized log-counts per million, you can
specify `kcdf = "Gaussian"` with GSVA.

Install the optional scoring package once if your R library lacks GSVA.

~~~r
BiocManager::install("GSVA")
~~~

### Run the example

This offline example simulates normalized expression for five matched donors,
each with one control (`C`) and one treated (`T`) sample. The simulated
treatment increases the first eight features and decreases the next eight.

~~~r
library(genekitr)

set.seed(11)
controls <- paste0("C", 1:5)
treated <- paste0("T", 1:5)
expr <- matrix(
  rnorm(30 * 10, mean = 5, sd = 0.4), nrow = 30,
  dimnames = list(paste0("g", 1:30), c(controls, treated))
)
expr[1:8, treated] <- expr[1:8, treated] + 1.3
expr[9:16, treated] <- expr[9:16, treated] - 1.2
pathways <- list(
  "Immune response" = paste0("g", 1:8),
  "Lipid metabolism" = paste0("g", 9:16),
  "Cell cycle" = paste0("g", c(17:22, 31:32)),
  "Low coverage" = paste0("g", c(23, 33:35))
)

fit <- pathwayScore(expr, pathways, kcdf = "Gaussian", min_size = 4)
fit$coverage[c("pathway", "matched", "members", "scored")]
round(fit$scores[, c("C1", "T1")], 2)
~~~

<!-- score-coverage -->

### Plot the sample scores

~~~r
p <- plotPathwayScore(fit)
p
~~~

<!-- sample-scores -->

> **A pathway score is a shorthand for a whole group of genes.** Instead of trying to read eight measurements for every sample separately, start with one score that summarizes how the measured pathway genes are expressed in each sample. To test a treatment effect, compare those scores using your study design.

Set `method = "ssgsea"` in `pathwayScore()` to rank features within each
sample and use the GSVA package's default ssGSEA normalization. Compare scores
from the same method, preprocessing and input matrix.

## Show within-pair differences

For a matched design, supply one row per pair with its identifier and the
reference and comparison sample IDs. The IDs must match the score matrix
columns. The heatmap centres the colour scale on zero and displays the
comparison score minus the reference score for each pair.

~~~r
pairs <- data.frame(
  pair = paste0("D", 1:5),
  reference = controls,
  comparison = treated
)
paired <- plotPathwayScore(fit, pairs = pairs)
paired
~~~

<!-- paired-scores -->

> **Pairing is like taking each person's temperature before and after a run.** First measure how much each person changed, then see whether the changes point in the same direction. Here each tile is the treated score minus the control score for the same donor. A positive difference means the treated score was higher.

To save the plot, pass it to `ggplot2::ggsave()`.

~~~r
ggplot2::ggsave(
  "paired-pathway-scores.pdf", paired,
  width = 180, height = 85, units = "mm"
)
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
