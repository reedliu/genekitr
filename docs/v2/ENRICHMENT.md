# Run, review and export pathway enrichment

You have measured thousands of genes and want to know which biological processes to look at first. This page shows how to ask two different questions of the same experiment. Are lots of genes from a pathway on your shortlist? Do its members tend to rank near the top or bottom of all the genes you tested?

Think of a **pathway or gene set** as a membership list, such as the genes involved in copying DNA. Enrichment compares that list with the genes in your experiment. You can then look up the individual genes that account for the result.

The [Quick start](../../README.md#quick-start) runs a small offline ORA. For your own data, choose the workflow that matches the input.

The examples on this page use the current GitHub `v2` branch. After installing the dependencies in Quick start, run `remotes::install_github("reedliu/genekitr", ref = "v2", upgrade = "never")` in a fresh R session.

See [the ORA and GSEA tool comparison](BENCHMARKS.md#compare-ora-and-gsea-tools) for statistical agreement, signal recovery, elapsed time and peak memory. The [candidate follow-up](BENCHMARKS.md#updated-enrichment-performance) compares warm and first-result ORA, shared-reference batches and multilevel GSEA with matched worker counts.

| Input | Analysis | Inspect and export |
| --- | --- | --- |
| Selected genes and all genes eligible for selection | `genORA(hits, gs, universe = tested)` | `plotEnrich(ora, plot_type = "dot")`, `exportEnrich(ora, dir)` |
| A named numeric statistic with one value per gene | `genGSEA(ranks, gs)` | `fit$gsea_df`, `plotGSEA(fit)`, `exportEnrich(fit, dir)` |
| Several groups or contrasts | `compareORA()` or `compareGSEA()` | `exportEnrich()` for a replayable analysis bundle |

> **When should I use ORA or GSEA?** ORA starts with a shortlist and asks which teams have more people on it than you would expect. GSEA looks at the whole leaderboard and asks which teams cluster near the top or bottom. In your analysis, the teams are pathways. Use ORA with a selected gene list and GSEA with a complete, signed gene ranking.

Use gene-set members from the same organism and the correct ID namespace. Record the annotation release supplied by the [geneset package](https://github.com/reedliu/geneset). For ORA, pass all tested genes and inspect the effective annotated background in `attr(ora, "enrichment_provenance")`. For GSEA, inspect duplicate and unmatched IDs before ranking. See [input diagnostics](INPUT_DIAGNOSTICS.md) for audited mappings, group comparisons and single-cell examples.

Once you have a pathway of interest, [trace it to hit genes and independent expression evidence](GENE_CONTEXT.md#from-a-pathway-to-gene-evidence).

## What do the reporting cutoffs do?

| Function | Setting | What it does |
| --- | --- | --- |
| `genORA()` | `p_cutoff = 0.05`, `q_cutoff = 0.15` | Keeps pathways whose nominal and adjusted P values both meet `p_cutoff`. It applies the Storey q cutoff when q values are available for all P-passing rows. |
| `genGSEA()` | `p_cutoff = 0.05`, `q_cutoff = 0.05` | Uses `p_cutoff` for nominal P and `q_cutoff` for the Storey q value. Use `q_cutoff = NULL` to skip the q filter, and inspect `p.adjust` for adjusted P values. |
| `compareORA()` and `compareGSEA()` | `fdr_cutoff = 0.05` | Fills `significant` from the BH-adjusted P values. The table retains all pathways and their test status. |

> **A row in the table and a significance flag answer different questions.** Start with `status` to see if the pathway was tested. Then read its adjusted P value and compare it with the threshold you chose.
>
> **Why adjust P values?** A raw P value describes how often the pathway's null model would give a result at least as extreme as the one you observed. Check many pathways and some may get a small P value by chance. The BH adjustment takes the whole set of tests into account. Storey's q value additionally estimates how many tests may follow the null model. Start by checking which method produced the column you are reading.

When checking inputs, put the method in the call, for example `checkEnrich(hits, method = "ORA", geneset = gs, universe = tested)`.

## Find out why the results are empty

When a run reports no terms, read its message to see whether to check IDs and background, size limits, or reporting cutoffs. Use `on_empty = "return"` to keep the empty result and its diagnostics. You can use the same argument with `genGSEA()`.

```r
ora <- genORA(hits, gs, universe = tested, on_empty = "return")
attr(ora, "enrichment_diagnostics")[c("status", "used_genes", "tested_sets", "reported_sets")]
```

| Status you may see | What to check |
| --- | --- |
| `no_ids_in_background` | Check whether the selected genes and background use the same species and ID type. |
| `no_size_eligible_sets` | Check gene-set sizes after restricting membership to the background or ranking. |
| `p_filtered` | Check how many pathways were tested and which P-value threshold was used. |

> **Read the counts from left to right.** Say 40 pathways were tested and zero were reported. The analysis ran, and none of the 40 passed the reporting filters. If the test count is zero, the status tells you where the run stopped.

To share the complete analysis, pass the original result to `exportEnrich()`. Open `diagnostics.tsv` to see where the terms dropped out, `mapping.tsv` for the ID audit, and `background.tsv` or `ranking.tsv` for the actual analysis inputs. The following commands create the bundle and then verify the replay in a new R session with the software versions in `manifest.R`.

```r
exportEnrich(ora, "ora-run")
```

```sh
Rscript --vanilla ora-run/replay.R
```

## Check sensitivity to analysis settings

Suppose you find a pathway worth following up. Would it still stand out if you made a different reasonable choice about the background or ranking? Change one setting at a time and see what moves.

1. Save the [prepared data](../site/examples/guides/pathway-context-example.rds) and the [complete R script](../site/examples/guides/enrichment-sensitivity.R) in the same folder.
2. Open that folder as a project in RStudio or set it as your R working directory. Run `file.exists("pathway-context-example.rds")` and check that R returns `TRUE`.
3. Run ORA first, then GSEA. Both steps use the same `example` and cell comparison.

The human cortex data compares mGPC/OPC cells with radial glia. The example follows four predefined GO terms. Start with one of them, oligodendrocyte differentiation (GO:0048709). The membership lists and expression results both use Ensembl gene IDs. [GSE162170](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162170) · [Gene evidence walkthrough](GENE_CONTEXT.md#from-a-pathway-to-gene-evidence)

### ORA with two experimental backgrounds

Think of the **background** as a box of names you could have drawn from and the **foreground** as the shortlist you actually drew. The shortlist here contains genes whose expression went up and whose gene-level adjusted P value is at most 0.05. The first run uses tested genes covered by the four pathway annotations. The second uses all eligible tested genes. Both start with the same shortlist, but the analysis only counts shortlisted genes present in its background.

```r
library(genekitr)
example <- readRDS("pathway-context-example.rds")
de <- subset(example$de, group == "mGPC/OPC")
hits <- de$gene_id[which(de$log2fc > 0 & de$p_adjust <= 0.05)]
backgrounds <- c(annotated = "annotated", supplied = "supplied")
ora_runs <- lapply(backgrounds, function(background) {
  compareORA(gene_lists = list(OPC = hits), universe = de$gene_id,
             geneset = example$geneset, ora_background = background)
})
lapply(ora_runs, function(run) {
  subset(run$results, term_id == "GO:0048709",
         select = c(background_size, foreground_size, overlap, p_adjust))
})
```

Read the row for GO:0048709 after running the code. In both settings, 58 measured genes belong to this pathway.

| Background for GO:0048709 | Background genes | Foreground genes used | Hits | Fold enrichment | BH-adjusted P |
| --- | ---: | ---: | ---: | ---: | ---: |
| Tested genes with an annotation | 464 | 117 | 19 | 1.30 | 0.142 |
| All eligible tested genes | 13,171 | 1,545 | 19 | 2.79 | 0.0000192 |

> **Why do the same 19 hits give different results?** A random draw of 117 from 464 genes would give about `117 × 58 ÷ 464 = 14.6` hits on average. Drawing 1,545 from 13,171 gives about 6.8. The observed 19 is farther above the second expectation, so the fold enrichment is larger.

::: {.example-figure}
![The first row uses genes covered by the annotations. The second uses all eligible tested genes. Filled circles are the 19 hits observed in both. Open diamonds show the expected counts in a random draw, 14.6 and 6.8.](../site/examples/guides/ora-background.svg){fig-alt="Both backgrounds have 19 observed hits. The expectations are 14.6 and 6.8."}
:::

[Figure PDF](../site/examples/guides/ora-background.pdf) · [Plot data (CSV)](../site/examples/guides/ora-background.csv)

At the 0.05 cutoff used here, the pathway passes only with the second background. Report both if background choice changes the conclusion. Choose your primary background based on which genes could have been selected in your experiment and how annotation coverage relates to your question.

### GSEA with two ways to rank the same genes

Put the same genes in two queues. First order them by the signed model statistic from the differential expression analysis. Then order them by the size and direction of the expression change, `log2FC`. Include only genes with a usable score in both columns.

> **Why might a gene move up or down?** Doubling expression gives a `log2FC` of 1. That number describes the size of the change. The model statistic here also accounts for uncertainty, so genes with similar changes can end up in a different order.

Use `score_col` to pick the score and `group` to label the comparison. Input ties follow the same gene ID order, and each run adjusts P values within the comparison.

```r
de$eligible <- is.finite(de$stat) & is.finite(de$log2fc)
de <- de[order(de$gene_id, method = "radix"), ]
gsea <- lapply(c(stat = "stat", log2fc = "log2fc"), function(score) {
  ranks <- prepareGSEA(de, score_col = score, eligible_col = "eligible",
                       ranked_scope = "all_tested")
  compareGSEA(ranks, geneset = example$geneset, adjust_scope = "per_group", seed = 1L)
})
lapply(gsea, function(run) run$results[c("term_id", "NES", "p_adjust")])
core <- lapply(gsea, function(run) {
  genes <- pathwayGenes(run, term_id = "GO:0048709")
  genes$gene_id[genes$contributes %in% TRUE]
})
lengths(core)
length(intersect(core$stat, core$log2fc))
```

| GO term | NES by model statistic | NES by log2FC | BH-adjusted P by model statistic | BH-adjusted P by log2FC |
| --- | ---: | ---: | ---: | ---: |
| GO:0007409 | 1.28 | 1.18 | 0.0379 | 0.136 |
| GO:0042063 | 1.75 | 1.79 | 0.0000296 | 0.00000154 |
| GO:0042552 | 1.66 | 1.87 | 0.00225 | 0.00000410 |
| GO:0048709 | 1.44 | 1.68 | 0.0379 | 0.00297 |

> **What does the sign of NES tell you?** A positive normalized enrichment score (NES) means the pathway's members tend to gather near the top of this ranking. A negative score puts them near the bottom. Read the adjusted P value on the same line when deciding if the evidence clears your chosen threshold.

GO:0048709 has a positive NES and an adjusted P value below 0.05 with both rankings. GO:0007409 also has two positive scores, but its adjusted P value is 0.136 when ranked by log2FC. Report the direction and the threshold decision separately.

> **Which genes drive the score?** GSEA walks down the ranking and adds to a running score each time it meets a pathway member. In this positive example, the leading edge is the set of pathway genes encountered by the time the score reaches its peak. GO:0048709 shares 15 such genes across the two rankings, with 4 extra in the model-statistic list.

::: {.example-figure}
![Each bar counts the leading-edge genes in one run. Both rankings found the same 15 genes in blue. The dashed section shows 4 extra genes from ranking by the model statistic.](../site/examples/guides/gsea-core.svg){fig-alt="Model-statistic and log2FC rankings return 19 and 15 leading-edge genes, with 15 shared."}
:::

[Figure PDF](../site/examples/guides/gsea-core.pdf) · [Plot data (CSV)](../site/examples/guides/gsea-core.csv)

Run the first line in RStudio's **Terminal** tab with both downloads in the current folder. Pick an output folder name that does not already exist. The second line reruns one GSEA analysis and verifies its statistics and leading-edge genes.

Open `enrichment-sensitivity.xlsx` in the new folder. Compare backgrounds and hits in `ora_terms`, compare rankings in `gsea_terms`, and find individual genes in `ora_hits` and `gsea_edges`. A blank contribution means no test result was available. `FALSE` means the pathway was tested and the gene did not contribute. The same tables are available as TSV files, alongside four replay folders.

```sh
Rscript --vanilla enrichment-sensitivity.R pathway-context-example.rds sensitivity-output
Rscript --vanilla sensitivity-output/gsea-stat/replay.R
```

## Simplify ORA and GSEA results

Pass one complete result from `genORA()` or `genGSEA()` to `simplifyEnrich()`. Use one collection at a time.

| Question | R code |
|---|---|
| Which terms represent the groups? | `short <- simplifyEnrich(ora)` |
| Which GSEA pathways represent each direction? | `short_gsea <- simplifyEnrich(fit)` then inspect `short_gsea$gsea_df` |
| Which hits would I miss by reading only the representative? | `attr(short, "enrich_map")$extra_hits` |
| How do I preserve specific GO processes? | `safe <- simplifyEnrich(ora, protect = TRUE)` |
| Where did a GO term go? | `viewGO(short, "GO:0034341")` |

Each representative keeps its own statistics. Grouping leaves enrichment P values unchanged. Separate clusters and positive, negative and zero NES stay apart. To compare thresholds, start again from the original result.

> **Grouping GO terms is like sorting a bookshelf.** Put books on similar topics together and use one title to label the shelf. You can still pull out any book. In Genekitr, `viewGO()` lets you pull out an original term and see its own P value and gene hits.

**GO** uses Resnik similarity within each ontology (default 0.3). Resnik uses annotation counts from the matching Bioconductor organism database. For a species without that database, group GO terms with [the Wang workflow](#go-analysis-without-a-species-orgdb).

**KEGG, Reactome and custom collections** require both full membership and observed hits to meet the Jaccard cutoff (default 0.5), with at least three shared hits. If a table lacks membership, use `simplifyEnrich(tab, geneset = "original.gmt")`. Match the original collection version and gene ID type.

## Find a GO term after simplification

This example uses real GO IDs with illustrative adjusted P values and gene IDs.
Install the human GO annotation packages listed under
[Reduce GO redundancy](#reduce-go-redundancy) to run it offline.
The [original-term lookup benchmark](BENCHMARKS.md#recover-the-original-term-after-simplification)
checks `viewGO()` against predefined GO terms in stimulation signatures.

### See the similarity group

```r
library(genekitr)
go <- data.frame(
  ID = c("GO:0034340", "GO:0034341"),
  p.adjust = c(0.001, 0.003),
  geneID = c("A/B/C", "A/B/D")
)
short <- simplifyEnrich(go, org = "human")
v <- viewGO(short)
v
```

<!-- viewgo-overview -->

### Look up an original term by GO ID

```r
term <- viewGO(v, "GO:0034341")
term
```

<!-- viewgo-id-result -->

### Search original terms by name

```r
matches <- viewGO(v, "interferon")
matches
```

<!-- viewgo-name-results -->

Use `as.data.frame(matches)` to get all columns, including the complete hit
lists. Query by group number with `viewGO(v, 1)`, or supply several complete
GO IDs. The overview previews up to ten groups. A single-term printout
previews up to 12 distinct hits.

<!-- go-grouping-figure -->

### Compare with protected grouping

```r
safe <- simplifyEnrich(go, org = "human", protect = TRUE)
m <- attr(safe, "enrich_map")
m[, c("ID", "proposed_representative", "representative", "decision")]
```

<!-- viewgo-protected -->

`protect = TRUE` allows a GO term to merge only into a more specific descendant along pure is-a links with the same nonempty set of observed hits (ORA) or leading-edge genes (GSEA). Grouping can change with annotation versions.

For plotting, use `plotEnrich(short, plot_type = "dot")` with a complete ORA result after simplification or `plotGSEA(short_gsea, plot_type = "bar")` for GSEA. Save the intact object with `saveRDS(short, "short.rds")` to keep group assignments and settings. For a spreadsheet, export the mapping with `write.csv(attr(short, "enrich_map"), "terms.csv", row.names = FALSE)`.

## Reduce GO redundancy

`simplifyGO()` groups terms separately within each Cluster and ontology. Choose the method that matches the annotation you have.

See the [GO reduction benchmark](BENCHMARKS.md#go-redundancy-reduction) for comparisons with GOSemSim, rrvgo and other selection strategies. The [ten-term display benchmark](BENCHMARKS.md#which-evidence-stays-visible-in-ten-terms) compares held-out recall and how many distinct genes the displayed terms cover.

| Available annotation | Similarity method | R call |
| --- | --- | --- |
| A matching Bioconductor organism database | Resnik uses that species' annotation counts. | `simplifyGO(ego, org = "human")` |
| GO term IDs and no organism database | Wang uses the GO ontology graph. | `simplifyGO(ego, sim_method = "Wang")` |

Install `GO.db`, `DBI` and `RSQLite` for either method. For human Resnik, also install the human annotation package with `BiocManager::install(c("GO.db", "DBI", "RSQLite", "org.Hs.eg.db"))`.

```r
short <- simplifyGO(ego, org = "human")
attr(short, "go_map")
attr(short, "go_settings")
```

Use `simplifyGO(ego)` when Genekitr recorded the organism. To keep more detail, increase the minimum similarity from 0.3, for example `simplifyGO(ego, org = "human", threshold = 0.5)`. The representative has the lowest q value, with adjusted P as a fallback. Unknown IDs and terms without usable counts stay in the output with a warning. Review the mapping before comparing results across annotation releases. Simplifying the display does not recompute enrichment P values.

For large Resnik groups the engine finds sets of terms connected by shared ancestors at the chosen similarity threshold. Complete linkage runs within each connected component. A connected component may contain multiple final clusters. Dense groups can still need quadratic memory. GO similarity uses local GO.db and organism annotations without GOSemSim or rrvgo. In the same process, ID conversion reuses per-species lookup indices for the current reference. ORA and GSEA filter gene-set memberships in batches. The original inputs and candidate evidence remain available for inspection.


## GO analysis without a species OrgDb

An OrgDb package connects an organism's gene IDs with functional annotations. If your species lacks a ready-made package, work from an existing table connecting gene IDs to GO terms. Use the same IDs in your expression data and annotation table, then use the relationships between GO terms to organize the enrichment results.

Use a gene-to-GO annotation file for your species to run enrichment. Then choose Wang to simplify the resulting GO terms using the ontology graph. The [geneset custom GO guide](https://reedliu.github.io/geneset/enrichment.html#custom-go) includes a worked example for *Lingula anatina* and links to the frozen inputs.

### If you already have enrichment results

With valid GO IDs and adjusted P values in your table, go directly to simplification.

```r
short <- genekitr::simplifyGO(ego, sim_method = "Wang")
head(attr(short, "go_map"))
```

### If you have your own annotations

Use a TSV named `gene-to-go.tsv` with `gene_id` and `go_id` columns, or open an eggNOG-mapper or InterProScan annotation file with `buildGOSets()`. Use the same feature IDs in the annotation and the differential expression table. Start with one GO ontology, such as biological process (BP).

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("GO.db", "AnnotationDbi", "DBI", "RSQLite"),
                     ask = FALSE, update = FALSE)

go <- geneset::buildGOSets("gene-to-go.tsv", ont = "bp", org = "My species")
go$type <- "custom"  # Keep the supplied feature IDs for enrichment.

# de.csv contains gene_id, padj and log2FoldChange for all tested features.
de <- read.csv("de.csv", colClasses = c(gene_id = "character"))
down <- subset(de, padj < 0.05 & log2FoldChange < 0)$gene_id
ora <- genekitr::genORA(down, go, universe = de$gene_id)

short <- genekitr::simplifyGO(ora, sim_method = "Wang")
head(attr(short, "go_map"))
```

The same route works with the prebuilt *Lingula* GO bundle from the geneset guide. In the checked example, 267 downregulated features and 2,486 tested features gave 168 ORA rows. With GO.db 3.23.1 and the default Wang threshold of 0.3, the grouped display retained 26 representatives. The mapping records how the original terms were assigned. Each representative keeps its original adjusted P value.

For a GSEA result, apply Wang to `fit$gsea_df` separately by NES direction. In 2.0.0, `simplifyEnrich()` uses Resnik for GO and has no Wang option, so use `simplifyGO(..., sim_method = "Wang")` for the workflows on this page.
