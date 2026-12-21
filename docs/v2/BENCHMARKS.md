# Genekitr benchmarks

These evaluations cover gene identifier conversion, GO redundancy reduction, enrichment and single-cell analysis. Each result names the input, the comparison and the version tested. Timing results come from the indicated development builds. The published Genekitr 2.0.0 release was rerun on the frozen ID, GO and Reactome examples identified below.

| Task | What the benchmark measures |
| --- | --- |
| [Gene identifier conversion](#gene-identifier-conversion) | Correct unique Entrez mappings, discordance, unresolved inputs and lookup time |
| [GO redundancy reduction](#go-redundancy-reduction) | Resnik matrix agreement and timing, representative selection and recovery of original terms |
| [ORA, GSEA and plot reuse](#ora-gsea-and-plot-reuse) | Agreement with reference calculations and the time saved by reusing a result for plotting |
| [Single-cell pseudobulk](#single-cell-pseudobulk) | Gene-by-cell-type agreement with method-specific reference results |

## Gene identifier conversion

### A mixed human and mouse challenge

Each species had 400 inputs with one reference Entrez ID. The four input classes had 100 records each: current symbols, previous symbols, unique aliases and Ensembl gene IDs. A success required returning the one reference ID as a unique result. The benchmark retained unresolved and failed queries in the denominator.

<!-- benchmark-id-challenge -->

| Configuration | Human, correct of 400 | Mouse, correct of 400 |
| --- | ---: | ---: |
| Genekitr `transId()`, development 1.3.0.9071 | **395** | **398** |
| AnnotationDbi / clusterProfiler `bitr()`, direct keys | 180 | 178 |
| Same OrgDb, official symbol first with alias fallback | 344 | 313 |
| NCBI Gene, local frozen lookup | 343 | 313 |
| MyGene.info, symbol and alias candidates combined | 344 | 306 |
| g:Convert, configured Entrez query | 132 | 147 |
| Ensembl BioMart, earlier archived queries | 230 | 297 |
| DAVID, earlier archived first pass | 181 | 187 |
| bioDBnet, earlier archived first pass | 331 | 287 |

Local OrgDb configurations used AnnotationDbi 1.74.0, clusterProfiler 4.20.0, org.Hs.eg.db 3.23.1 and org.Mm.eg.db 3.23.0. The Genekitr shared annotation snapshot was dated 2 December 2026. HGNC and MGI informed both that reference and the challenge labels. These counts measure recovery on this deliberately mixed panel. The online configurations used different query dates and namespace handling, and some mouse requests were incomplete. [Public ID sources and lookup methods](#benchmark-sources)

### Real 10x features and mapping decisions

Genekitr 2.0.0 reproduced the archived Genekitr counts on human PBMC 1k v3 and mouse Neuron 1k v3, with the same frozen gene reference and OrgDb fallback. The reference target came from the original Ensembl feature through a frozen Ensembl 116 cross-reference. The `bitr()` rows are archived predictions on those same features.

| Input supplied to the tool | Human PBMC, correct / discordant | Mouse neurons, correct / discordant |
| --- | ---: | ---: |
| Evaluable features | 13,417 | 14,353 |
| `bitr()` with symbols and alias fallback | 13,062 / 26 | 14,285 / 22 |
| Genekitr 2.0.0 with symbols | 13,097 / 28 | 14,291 / 17 |
| Genekitr 2.0.0 with symbols and `crosscheck` | 13,096 / 16 | 14,291 / 9 |
| `bitr()` with original Ensembl IDs | 13,389 / 0 | 14,331 / 0 |
| Genekitr 2.0.0 with original Ensembl IDs supplied | 13,389 / 0 | 14,336 / 0 |

The extra `crosscheck` rule reduced discordant symbol mappings in both matrices and left one fewer correct result for human PBMC. Keeping the original Ensembl feature ID gave both tools zero discordant results under the Ensembl-anchored reference on these two matrices. Unresolved counts are in the downloadable summary. [10x feature counts and release replay (CSV)](../site/examples/benchmarks/id-matrix-replay.csv)

### Lookup time depends on the input

This older development test used Genekitr 1.3.0.9017 on one arm64 Mac with the reference already loaded. Times are medians for subsequent batches and include returning aligned results. The Genekitr mixed batches also include its mapping audit. The 100,000-row batches repeat features from the two source matrices.

| Input | Genekitr | clusterProfiler `bitr()` |
| --- | ---: | ---: |
| Human, 480 mixed IDs | 0.697 s | 1.440 s |
| Mouse, 480 mixed IDs | 0.530 s | 1.097 s |
| Human, 100,000 symbols | 1.152 s | 0.726 s |
| Mouse, 100,000 Ensembl IDs | 0.615 s | 0.250 s |

Genekitr processed each mixed batch in one call. The `bitr()` route split the inputs by known type. In new R sessions the Genekitr mixed batches took 3.477 s for human and 3.281 s for mouse. `bitr()` was faster on the two single-type examples shown. [Use original IDs and inspect mapping decisions](GENE_IDS.md)

## GO redundancy reduction

### Resnik matrix speed and agreement

The controlled benchmark used Genekitr 1.3.0.9081 and GOSemSim 2.38.3. Both engines computed a fresh matrix from prebuilt ancestor lists and the same information content. Seven alternating rounds with five calls per round on arm64 macOS measured only matrix calculation and three-decimal rounding.

| GO biological process input | Genekitr | GOSemSim | Ratio of elapsed times | Identical matrix cells |
| --- | ---: | ---: | ---: | ---: |
| Human PBMC3k, 410 terms | 0.931 ms | 153.605 ms | 165.1× | 168,100 / 168,100 |
| Mouse liver GSE288486, 500 terms | 1.111 ms | 195.925 ms | 176.3× | 250,000 / 250,000 |

With each package's own information content, default representative assignments agreed on 410 of 410 human terms and 498 of 500 mouse terms in a separate pipeline comparison against GOSemSim plus rrvgo 1.24.0. The timed matrix ratios above describe the shared-input calculation. Genekitr 2.0.0 reproduced both archived Genekitr matrices and all 910 archived Genekitr assignments using GO.db 3.23.1, org.Hs.eg.db 3.23.1 and org.Mm.eg.db 3.23.0. [Matrix timing and agreement (CSV)](../site/examples/benchmarks/go-resnik-matrix.csv) · [Data and comparator references](#benchmark-sources)

In a separate first-use comparison on the mouse 500-term set, the median from package loading to a reduced table was 0.737 s for Genekitr and 22.737 s for GOSemSim plus rrvgo. Each route used three fresh R processes. These pipeline times include setup and clustering, and the rrvgo route also computes term sizes and redundancy metrics. Repeated timings and agreement depend on the method, ontology and annotation version. Wang scores differed between implementations in the archived tests.

### Which evidence stays visible in ten terms?

In a separate development benchmark, each of 34 mouse expression signatures from MSigDB 2026.1.Mm withheld approximately 20% of its genes before ORA. The outcome is the mean percentage of those held-out genes covered by the combined members of the ten displayed terms. Each strategy received the same ORA table. Settings included Genekitr 1.3.0.9085 Resnik at 0.3, simplifyEnrichment 2.5.1 binary cut, aPEAR 1.0.0 hierarchical clustering, GOSemSim 2.38.3 with rrvgo 1.24.0 selection rules, and a WebGestaltR weighted set-cover implementation.

<!-- benchmark-go-display-budget -->

| Selection strategy | Held-out recall | Mean genes in term union |
| --- | ---: | ---: |
| Genekitr | **29.22%** | 1,510 |
| Genekitr with protection | 25.87% | 1,135 |
| GOSemSim + rrvgo rules | 29.65% | 1,499 |
| simplifyEnrichment binary cut | 27.49% | 1,463 |
| aPEAR hierarchical | 28.01% | 1,465 |
| WebGestaltR weighted set cover | 34.73% | 2,011 |
| Adjusted P only | 25.54% | 1,144 |

Compared with adjusted P alone, Genekitr recovered 3.68 percentage points more held-out genes (paired 95% interval 1.39–6.00). Weighted set cover recovered more genes and covered the largest member union. When a post-hoc calculation equalized the number of candidate genes, expected recall for Genekitr fell below adjusted P alone. The coverage benefit therefore applies to the ten-term display budget. [Recall, term-member counts and selection times (CSV)](../site/examples/benchmarks/go-display-budget.csv) · [Simplify GO terms](ENRICHMENT.md#reduce-go-redundancy)

### Recover the original term after simplification

In 92 mouse immune-stimulation signatures containing a predefined response term, both default and protected grouping let `viewGO()` recover the original ID, statistics and hits in 92 of 92 cases. The predefined label was absent from 130 nonempty inputs, and neither mode returned a match for those labels. Among 91 longer signatures, the exact target was visible in the first ten representatives before any refill in 9 default outputs and 35 protected outputs. This compares known-term lookup and display choices for the published GSE202186 signatures. [Original term lookup](ENRICHMENT.md#find-a-go-term-after-simplification) · [GSE202186](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202186)

## ORA, GSEA and plot reuse

| Test with matched inputs | Observed agreement |
| --- | --- |
| `genORA()` vs clusterProfiler `enricher()`, development 1.3.0.9043 | 569 hit-containing terms across three inputs agreed on hits, raw P, BH-adjusted P and q values. |
| `genGSEA()` vs direct fgsea 1.38.0, same multilevel settings | All 1,544 estimable statistical rows and 766 reported leading-edge sets agreed across the three inputs. |
| `genGSEA()` vs clusterProfiler 4.20.0 GSEA | Of 1,543 comparable rows, all agreed on NES direction and leading-edge membership, and 1,522 agreed on the BH 0.05 call. |
| Genekitr 2.0.0, frozen Reactome input | 492 ORA rows agreed with `enricher()`. All 1,436 GSEA statistical rows and 704 reported leading-edge sets agreed with the matched direct fgsea run. |

The three inputs were two fetal brain rankings from GSE162170 and a frozen human Reactome 2026.2.Hs example with 18,591 ranked Entrez IDs. ORA used the same background and gene sets, the first 200 ranked IDs and gene-set size 10–500. Direct fgsea used seed 1, a single worker, 1,000 simple permutations for the multilevel estimate and an epsilon of 1e-10. The clusterProfiler GSEA route used its own multilevel implementation. [Per-dataset development agreement (CSV)](../site/examples/benchmarks/enrichment-agreement.csv) · [GSE162170](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162170)

On the Reactome example, drawing the same three pathways to PDF took a median **0.675 s** when Genekitr reused the saved fit, compared with **6.495 s** for a route that refit fgsea before drawing. The enrichment fit itself was similar in timing, **5.738 s** with Genekitr and **5.858 s** using direct fgsea. These timings are from development build 1.3.0.9043 on arm64 macOS. [Enrichment workflow](ENRICHMENT.md) · [Figures that reuse analysis results](PANELS.md)

## Single-cell pseudobulk

The `cellDE(compare = TRUE)` development check (1.3.0.9033) compared edgeR 4.10.7, limma-voom 3.68.5 and DESeq2 1.52.0 with a shared donor design and prefilter. The method-specific reference checks covered 10,261 gene-by-cell-type rows in human Kang PBMC and 27,130 in a mouse Crowell dataset. Seventeen DESeq2 P values were unavailable in the mouse results. `cellDE()` retains each method's effects and adjusted P values, and records fit issues by cell type. [Single-cell workflow](INPUT_DIAGNOSTICS.md#from-a-single-cell-de-table-to-pathway-evidence) · [Kang PBMC study](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583)

## Benchmark sources

- The mixed-ID challenge used [HGNC](https://www.genenames.org/) and [Mouse Genome Informatics](https://www.informatics.jax.org/) labels. The feature-level check used [10x human PBMC 1k v3](https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3/pbmc_1k_v3_filtered_feature_bc_matrix.tar.gz), [10x mouse Neuron 1k v3](https://cf.10xgenomics.com/samples/cell-exp/3.0.0/neuron_1k_v3/neuron_1k_v3_filtered_feature_bc_matrix.tar.gz) and an Ensembl 116 cross-reference. Local tool documentation is available for [AnnotationDbi](https://bioconductor.org/packages/AnnotationDbi/) and [clusterProfiler](https://bioconductor.org/packages/clusterProfiler/).
- Resnik input terms came from [10x PBMC3k](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz) and [GSE288486](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288486). Read the method references for [GOSemSim](https://bioconductor.org/packages/GOSemSim/) and [rrvgo](https://bioconductor.org/packages/rrvgo/). The ten-term comparison used [MSigDB mouse signatures](https://www.gsea-msigdb.org/gsea/msigdb/mouse/collections.jsp) and [GO.db](https://bioconductor.org/packages/GO.db/).
- Ranked enrichment used [fgsea](https://bioconductor.org/packages/fgsea/) and frozen [Reactome](https://reactome.org/) collections. These references describe the underlying data and tools. The numerical comparisons on this page are Genekitr project evaluations.
