# Linked figures for molecular evidence

To get from a result to the genes or samples behind it, read along one linked figure. Pick the question, then follow the curve, small hit marks and heatmap to the corresponding measurements. Each example shows the finished figure and the R call that builds it.

`plotPanel()` selects a layout from the result you supply. A GSEA comparison aligns the enrichment curves, ranked hits, and leading-edge measurements. An ORA result can link terms to the genes they share and the molecular values you measured. Expression matrices, survival results, and protein structures each have a layout that keeps related readouts aligned. For pathway reactions and directional volcano panels, see [pathway figures](COMPOSITE.md).

Inspect `attr(p, "plot_data")` to recover the plotted values and IDs. Save an editable vector PDF with `ggplot2::ggsave("panel.pdf", p, width = 183, height = 115, units = "mm")`. Use a height of 125 mm for protein figures.

The [plot reuse benchmark](BENCHMARKS.md#plot-reuse-timing) reports the time to draw GSEA plots from a saved fit and to redraw after refitting.

### Is enrichment consistent across groups?

Start with compareGSEA output and a named gene label vector. Kang and HIRIS B cells and CD14 monocytes have positive NES after IFN-beta treatment. Dots locate the largest absolute running scores. Each row uses the same colour for its curve, hit marks and leading-edge genes. Adjusted P values come from the saved analysis. Curves use rank percentiles because B cells and monocytes have different ranking sizes. The matrix shows 16 of 70 leading-edge genes. Of the 70 genes, 36 occur in all four leading edges. Gene columns use a different order from the rank axis.

```r
p <- plotPanel(fit, term = "HALLMARK_INTERFERON_ALPHA_RESPONSE", labels = symbols)
```

![Is enrichment consistent across groups?](evidence-gsea.png)

### Which genes contribute to several terms?

Use one genORA group and a numeric matrix keyed to original input IDs. Bubble area encodes hits. Follow each line to a bracket of genes with the same term memberships. Heatmap rows stay aligned to these genes. The legend uses the supplied unit. GSE288486 shows log2 fold changes in fasted mouse liver. KO denotes Cpt2 knockout and DKO denotes Atf3/Cpt2 double knockout. The ORA uses the upregulated genes in KO versus wild type. Overlapping annotations can produce several related terms.

```r
p <- plotPanel(ora, values = log2fc, unit = "log2 FC")
```

![Which genes contribute to several terms?](evidence-ora.png)

### Do the samples separate by condition?

Pass a complete gene-by-sample matrix of normalized expression and a named group vector. The HIRIS example uses five donors with control (C) and IFN-beta (I) samples. Gene-centred PCA and Pearson correlations use the same 12,518 genes. Read across each sample row to its PC1 and PC2 scores. Donor effects can coexist with treatment differences.

```r
p <- plotPanel(log_cpm, group = condition)
```

![Do the samples separate by condition?](evidence-pca.png)

> **What is one point in the PCA plot?** One point is one sample. PCA summarizes thousands of measurements on two axes so samples with similar overall patterns can appear close together. The correlation view compares samples a different way. Use the two views to spot samples worth checking.

### Is expression associated with survival?

For TCGA LUAD, expression is batch-normalized RSEM. Expression above the median defines the high group. Shading gives pointwise confidence intervals. Follow the time axis down to the risk counts. The single continuous Cox estimate is per standard deviation in 501 patients. The analysis has no adjustment for stage or other clinical factors.

```r
p <- plotPanel(genSurv("MKI67", study = "LUAD"))
```

![Is expression associated with survival?](evidence-survival.png)

> **How do you read the steps in a survival curve?** Pick a follow-up time and read the two estimates at that point. Then look below at how many people in each group were still being followed and had not had the event. Near the right edge, there may be very few people left, and changes can be harder to interpret. The plot describes an association in these groups.

### Where are the annotated substitutions?

The predicted Q3KQV9 backbone and sequence use the same pLDDT scale. Variant colours link the projected positions to their InterPro ranges. A319V and P373S both overlap three InterPro ranges. These annotations describe families and a superfamily. The local confidence score does not establish pathogenicity.

```r
p <- plotPanel(genStructure("UAP1L1"))
```

![Where are the annotated substitutions?](evidence-protein.png)
