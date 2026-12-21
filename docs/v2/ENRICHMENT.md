# Run, review and export pathway enrichment

The [Quick start](../../README.md#quick-start) runs a small offline ORA. For your own data, choose the workflow that matches the input.

| Input | Analysis | Inspect and export |
| --- | --- | --- |
| Selected genes and all genes eligible for selection | `genORA(hits, gs, universe = tested)` | `plotEnrich(ora, plot_type = "dot")`, `exportXlsx(ora)` |
| A named numeric statistic with one value per gene | `genGSEA(ranks, gs)` | `fit$gsea_df`, `plotGSEA(fit)`, `exportXlsx(fit)` |
| Several groups or contrasts | `compareORA()` or `compareGSEA()` | `exportEnrich()` for a replayable analysis bundle |

Use gene-set members from the same organism and the correct ID namespace. Record the annotation release supplied by the [geneset package](https://github.com/reedliu/geneset). For ORA, pass all tested genes and inspect the effective annotated background in `attr(ora, "enrichment_provenance")`. For GSEA, inspect duplicate and unmatched IDs before ranking. See [input diagnostics](INPUT_DIAGNOSTICS.md) for audited mappings, group comparisons and single-cell examples.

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

**GO** uses Resnik similarity within each ontology (default 0.3). Higher thresholds generally keep more terms. Install the matching organism database and GO dependencies once, for example `BiocManager::install(c("GO.db", "org.Hs.eg.db", "DBI", "RSQLite"))` for human data. Supply `org` for a table without organism metadata.

**KEGG, Reactome and custom collections** require both full membership and observed hits to meet the Jaccard cutoff (default 0.5), with at least three shared hits. If a table lacks membership, use `simplifyEnrich(tab, geneset = "original.gmt")`. Match the original collection version and gene ID type.

## Find a GO term after simplification

Try this small example with real GO IDs and illustrative P values and gene labels.

```r
library(genekitr)
go <- data.frame(
  ID = c("GO:0034340", "GO:0034341"),
  p.adjust = c(0.001, 0.003),
  geneID = c("A/B/C", "A/B/D")
)
short <- simplifyEnrich(go, org = "human")
v <- viewGO(short)
viewGO(v, "GO:0034341")
viewGO(v, "interferon")
safe <- simplifyEnrich(go, org = "human", protect = TRUE)
m <- attr(safe, "enrich_map")
m[, c("ID", "proposed_representative", "representative", "decision")]
```

The type II interferon response has adjusted P = 0.003 and hits A, B and D. If the type I response represents both terms, the type II row in `attr(short, "enrich_map")` lists D in `extra_hits`. The two processes can share genes without being interchangeable. Grouping can change with annotation versions.

`protect = TRUE` allows a GO term to merge only into a more specific descendant along pure is-a links with the same nonempty set of observed hits (ORA) or leading-edge genes (GSEA). This can keep nearly every row. Check the full result before limiting a figure to ten terms.

The overview prints up to ten groups. Search all original terms by name, group number (`viewGO(v, 1)`) or ID (`viewGO(v, c("GO:0034340", "GO:0034341"))`). A single match previews up to 12 distinct IDs. Use `as.data.frame(viewGO(v, 1))` for all columns, including `geneID` for ORA or `core_enriched_geneID` for GSEA. Only terms present in the original input are searchable.

For plotting, use `plotEnrich(short, plot_type = "dot")` with a complete ORA result after simplification or `plotGSEA(short_gsea, plot_type = "bar")` for GSEA. Save the intact object with `saveRDS(short, "short.rds")` to keep group assignments and settings. For a spreadsheet, export the mapping with `write.csv(attr(short, "enrich_map"), "terms.csv", row.names = FALSE)`.

## Reduce GO redundancy

`simplifyGO()` groups terms separately within each Cluster and ontology. Install GO.db and the required organism database with `BiocManager::install(c("GO.db", "org.Hs.eg.db"))`. The local engine reads annotation data with DBI and RSQLite. Wang uses GO.db alone for the graph and needs no organism database.

```r
short <- simplifyGO(ego, org = "human")
attr(short, "go_map")
attr(short, "go_settings")
```

Use `simplifyGO(ego)` when Genekitr recorded the organism. To keep more detail, increase the minimum similarity from 0.3, for example `simplifyGO(ego, org = "human", threshold = 0.5)`. The representative has the lowest q value, with adjusted P as a fallback. Unknown IDs and terms without usable counts stay in the output with a warning. Review the mapping before comparing results across annotation releases. Simplifying the display does not recompute enrichment P values.

For large Resnik groups the engine finds sets of terms connected by shared ancestors at the chosen similarity threshold. Complete linkage runs within each connected component. A connected component may contain multiple final clusters. Dense groups can still need quadratic memory. GO similarity uses local GO.db and organism annotations without GOSemSim or rrvgo. In the same process, ID conversion reuses per-species lookup indices for the current reference. ORA and GSEA filter gene-set memberships in batches. The original inputs and candidate evidence remain available for inspection.
