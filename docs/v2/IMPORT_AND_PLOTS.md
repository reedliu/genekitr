# Import enrichment results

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
plotEnrich(utils::head(result, 10), plot_type = "dot",
           term_metric = "Count", stats_metric = "p.adjust")
```

Choose `term_metric` and `stats_metric` from the result's available columns.
PANTHER and ShinyGO use `qvalue` for the reported FDR. For GSEA from
clusterProfiler, use `importCP(object, type = "gsea")` with `plotGSEA()` to
include the ranking and term membership.
