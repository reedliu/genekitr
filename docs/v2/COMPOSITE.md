# Read a pathway across genes and samples

A pathway list tells you where a signal appeared. These figures help you trace it. Follow a GSEA curve to individual genes, use a reaction map to find changes in enzymes, or compare enrichment for genes that go up and down. Start by following one mark or one color in an example.

### Which genes drive a ranked pathway?

Start with one result from `genGSEA()` and a numeric matrix with the same gene IDs as the ranking. Each column can represent a paired difference for one donor. Supply a named vector of symbols with `labels` to change the printed names while preserving the IDs. The colours use the supplied values, centred on zero.

```r
term <- fit$gsea_df$ID[1]
p <- plotGSEA(fit, show_pathway = term, heatmap = paired, top = 24,
              legend = "Paired log2 CPM difference")
attr(p, "plot_data")$displayed
ggplot2::ggsave("leading-edge.pdf", p, width = 183, height = 121, units = "mm")
```

**Compact layout**

Use the boxed rank interval to trace the displayed genes to the matrix. Each row is one donor in matrix column order. The dashed line marks the running-score peak. Use a named symbol vector for long IDs.

```r
p <- plotGSEA(fit, heatmap = paired, show_pathway = term, labels = symbols,
              title = "Interferon-alpha response", layout = "panel")
ggplot2::ggsave("gsea-panel.pdf", p, width = 105, height = 96, units = "mm")
```

![Compact gsea panel](panel-gsea.png)

**Default layout**

![Ranked interferon response with paired changes from five B-cell donors](linked-gsea.png)

In [GSE306664](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE306664), each row shows one donor after 21 h of IFN-beta stimulation minus the paired control. The interferon-alpha response is the gene-set name. Green ticks mark the 66 leading-edge genes among 81 hits. The connecting lines trace the first 24 to the matrix. All 120 displayed differences are positive. The raw P reached the fgsea calculation floor of 1e-10, so treat the reported adjusted P as approximate. For a negative NES, selection starts at the lower end of the ranking and the display retains rank order.

### Where do enzyme transcripts change?

Supply a log2 fold-change matrix with unique gene symbols in rows and contrasts in columns. The optional adjusted P matrix is matched by row and column names.

```r
p <- plotPathway(log2fc, padj)
subset(attr(p, "plot_data"), significant)
ggplot2::ggsave("enzymes.pdf", p, width = 183, height = 235, units = "mm")
```

**Compact layout**

The built-in map accepts up to six short contrast names. Columns run in the same order at every reaction. KO denotes Cpt2 knockout and DKO denotes Atf3/Cpt2 double knockout. A cross indicates adjusted P below 0.05. A dash marks a missing effect. Keep the default layout for custom steps.

```r
p <- plotPathway(log2fc, padj, layout = "panel")
ggplot2::ggsave("carbon-panel.pdf", p, width = 105, height = 202, units = "mm")
```

![Compact carbon panel](panel-carbon.png)

**Default layout**

![Glycolysis, pyruvate reactions and the TCA cycle in fasted mouse liver](linked-carbon.png)

The [GSE288486](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288486) example compares Cpt2 knockout, Atf3/Cpt2 double knockout and wild type after a 24 h fast, with four male mice per group. Dots mark adjusted P below 0.05. Grey cells mark missing effects. Aldoa had ambiguous source rows, so its effects are unavailable. A ring marks a missing adjusted P. Reaction order helps locate changes in transcripts. Inferring flux would require additional measurements.

To draw a different pathway, supply one row per gene and reaction. Keep the genes for a reaction together.

```r
x <- matrix(c(-1, .2, 1, .6), 2,
            dimnames = list(c("HK2", "GPI"), c("A","B")))
steps <- data.frame(gene = rownames(x), pathway = "Glycolysis",
                    from = c("Glucose","G6P"), to = c("G6P","F6P"))
plotPathway(x, steps = steps)
```

### Do the two directions point to different pathways?

Supply one contrast with a unique `gene` column, `logFC` and `padj`. Keep all tested rows. Pass a gene-set collection to run separate `genORA()` analyses with a shared background. To reuse a grouped ORA table, supply it as `enrich` with `Cluster` values `up` and `down`. Check that both the contrast and the background match.

```r
p <- plotVolcano(de, enrich = pathways, show_gene = c("Pdk4", "Uap1l1"))
attr(p, "plot_data")$up
ggplot2::ggsave("direction.pdf", p, width = 183, height = 167, units = "mm")
```

**Compact layout**

The shaded columns align the two ORA panels to the fold-change thresholds. Red points pass both cutoffs. Blue points pass only the P cutoff. Grey points miss the P cutoff. At ±7, 13 of the 25,416 genes lie outside the view and still count in the analysis. Use short terms and only a few labels.

```r
p <- plotVolcano(de, enrich = pathways, x_limit = 7, layout = "panel")
ggplot2::ggsave("volcano-panel.pdf", p, width = 105, height = 143, units = "mm")
```

![Compact volcano panel](panel-volcano.png)

**Default layout**

![Up and down GO biological processes alongside a volcano plot for mouse liver](linked-volcano.png)

> **Read a volcano plot from left to right, then from bottom to top.** Left and right typically show decreases and increases in expression. Higher points mean smaller P values on the plotted scale. Check the axis label for which P value was used. Separate enrichment runs show the pathways that get more hits in each list.

For [GSE288486](https://doi.org/10.1016/j.jbc.2025.108468), 1,317 downregulated and 921 upregulated genes passed adjusted P < 0.05 and absolute log2 fold change > 1. Of these, 983 and 701 had annotations in the 16,261-gene background. Both bar panels use the same adjusted P scale. The example uses `x_limit = 10` to zoom in. Two genes beyond the view still count in the totals. The default shows the full range. Adjust `top` to show more terms and increase figure height for long labels.

### Local KEGG reaction maps

Pass your differential expression table directly. Use exact organism-specific symbols, Entrez IDs or KEGG gene IDs in a gene column or row names. DESeq2 results, edgeR topTags and limma tables work with their standard column names. Use base-2 effects. Raw P values alone produce no significance marks. Install xml2 and png for both layouts.

```r
# Example table with illustrative values
deg <- data.frame(gene = c("Cpt2", "Ehhadh"), log2FC = c(-1, 2), padj = c(.01, .03))
p <- plotPathway(deg, "mmu00071")
overview <- plotPathway(deg, "mmu00071", layout = "native")
size <- attr(p, "size_mm")
ggplot2::ggsave("reactions.pdf", p, width = size[1], height = size[2], units = "mm")
attr(p, "pathway")$rx
attr(p, "plot_data")
```

For multiple comparisons add a contrast, group or cluster column with one row per gene per comparison. Up to six comparisons are shown in order of appearance. Keep one column per role. A named log2FC vector also works. Existing matrix calls such as `plotPathway(log2fc, padj, pathway = "mmu00071")` remain valid.

Use mmu00250 for mouse alanine, aspartate and glutamate metabolism. Use hsa00071 for human fatty acid degradation. Brackets join reactions with the same gene set. Wide gene sets can span two adjacent heatmaps with identical contrast headings. Read both blocks within the same bracket. Inspect `attr(p, "reaction_rows")` and `attr(p, "reaction_tiles")` by `group` to trace each plotted enzyme back to its reactions. The default layout shows gene-linked reactions, with separate cells for each gene. The native layout uses the KEGG background image and displays effect sizes only. Each numbered box uses one row per comparison and one column per gene. The enlarged key on the right repeats those effects with genes in rows and comparisons in columns. Match `attr(overview, "node_tiles")` to `attr(overview, "key_tiles")` by index, kegg and contrast. Grey means missing, and expression alone cannot establish metabolic flux.

On first use KEGG receives the pathway ID. Input matrices stay local. Use `offline = TRUE` to require local files, or supply a new `cache` directory to refresh. Follow [KEGG terms](https://www.kegg.jp/kegg/legal.html) for personal use. Keep KGML, annotations and images local.
