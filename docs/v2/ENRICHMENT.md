# Run, review and export pathway enrichment

The [Quick start](../../README.md#quick-start) runs a small offline ORA. For your own data, choose the workflow that matches the input.

See [the ORA and GSEA tool comparison](BENCHMARKS.md#compare-ora-and-gsea-tools) for statistical agreement, signal recovery, elapsed time and peak memory. The [candidate follow-up](BENCHMARKS.md#updated-enrichment-performance) compares warm and first-result ORA, shared-reference batches and multilevel GSEA with matched worker counts.

| Input | Analysis | Inspect and export |
| --- | --- | --- |
| Selected genes and all genes eligible for selection | `genORA(hits, gs, universe = tested)` | `plotEnrich(ora, plot_type = "dot")`, `exportEnrich(ora, dir)` |
| A named numeric statistic with one value per gene | `genGSEA(ranks, gs)` | `fit$gsea_df`, `plotGSEA(fit)`, `exportEnrich(fit, dir)` |
| Several groups or contrasts | `compareORA()` or `compareGSEA()` | `exportEnrich()` for a replayable analysis bundle |

> **When should I use ORA or GSEA?** ORA starts with a shortlist and asks which teams have more people on it than you would expect. GSEA looks at the whole leaderboard and asks which teams cluster near the top or bottom. In your analysis, the teams are pathways. Use ORA with a selected gene list and GSEA with a complete, signed gene ranking.

For single ORA in a new R session, Genekitr 2.0.0 took about one fifth to one quarter of clusterProfiler's time from package loading to the first result on four Reactome inputs. After package loading, `enricher()` had the shorter first call. In a separate shared-background test, Genekitr 2.0.0 processed 12 groups in 119.0 ms and `compareCluster()` took 354.5 ms. The ORA comparison matched raw P values, BH-adjusted P values and hit membership across 3,177 terms. [Cross-study timing and agreement](BENCHMARKS.md#single-call-ora-across-studies) · [Shared-background benchmark](BENCHMARKS.md#repeated-ora)

Use gene-set members from the same organism and the correct ID namespace. Record the annotation release supplied by the [geneset package](https://github.com/reedliu/geneset). For ORA, pass all tested genes and inspect the effective annotated background in `attr(ora, "enrichment_provenance")`. For GSEA, inspect duplicate and unmatched IDs before ranking. See [input diagnostics](INPUT_DIAGNOSTICS.md) for audited mappings, group comparisons and single-cell examples.

Once you have a pathway of interest, [trace it to hit genes and independent expression evidence](GENE_CONTEXT.md#from-a-pathway-to-gene-evidence).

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
