# Import enrichment results and prepare figures

`importEnrich()` accepts local files and R objects. The result is a data
frame with standardized plotting columns and an `enrichment_source`
attribute. Use a single analysis or comparable groups from the same analysis
when drawing a pathway matrix.

| Producer | Input | Plot fields |
|---|---|---|
| clusterProfiler, DOSE, ReactomePA | `enrichResult`, `compareClusterResult`, `gseaResult`, or a standard result table | Fold enrichment or NES and original adjusted statistics |
| g:Profiler | `gost()` output or an export with API fields such as `native`, `intersection_size`, and `term_size` | Rich factor and the corrected `p_value` |
| Enrichr | A table or download for one gene-set library | Adjusted P value, overlap count and rich factor when the overlap fraction is present |
| PANTHER | Overrepresentation text report or spreadsheet with `source = "panther"` | Fold enrichment, rich factor, raw P value and FDR |
| ShinyGO | Enrichment table or CSV export | Fold enrichment, rich factor and FDR |
| fgsea | R result data frame or TSV summary | NES and adjusted P value. The original R list-column supplies leading-edge genes |
| Broad GSEA | Tab-delimited `gsea_report_for_*.tsv` or text `.xls` | NES, nominal P value and FDR q-value |

```r
library(genekitr)

result <- importEnrich("enrichr-results.tsv")
plotEnrich(utils::head(result, 10), plot_type = "dot")
p <- plotPathway(result, n_term = 10)

ggplot2::ggsave("enrichment.pdf", p, width = 170, height = 110,
                units = "mm", device = grDevices::cairo_pdf, bg = "white")
ggplot2::ggsave("enrichment.tiff", p, width = 170, height = 110,
                units = "mm", dpi = 600, compression = "lzw", bg = "white")
write.csv(p$data, "enrichment-source.csv", row.names = FALSE)
```

A GSEA summary supplies the statistics for `plotPathway()`. A running
enrichment curve also requires the original ranking and term memberships.
Imported nominal P values remain in their own column. The matrix only uses
adjusted statistics to mark significance.

For a `cellEnrichment()` result, call `plotPathway(fit)` directly. Fold
enrichment is the observed overlap divided by its expectation under the
effective ORA background. A tested zero overlap is displayed at zero.
Crosses identify unavailable values, including terms missing from a filtered
export. Circles mark significance within each group at `fdr_cutoff`. For the
ORAs and GSEAs from the same PBMC study, use the [figure
example](pathway-figures.R) and [analysis walkthrough](cell-enrichment-pbmc.R).
