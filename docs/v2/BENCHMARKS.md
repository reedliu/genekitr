# Genekitr benchmarks

Bring a question to this page. How many gene IDs were resolved correctly? Did the tools return the same hits and P values? How long did it take to get the first table after starting R? Check the input in the row you are reading and whether the number measures time, results or memory.

These evaluations cover gene identifier conversion, GO redundancy reduction, enrichment and single-cell analysis. Genekitr 2.0.0 is the release baseline. Tables name the inputs, comparator and metric. Development measurements are marked at the point of comparison.

| Task | What the benchmark measures |
| --- | --- |
| [Gene identifier conversion](#gene-identifier-conversion) | Correct unique Entrez mappings, discordance, unresolved inputs and lookup time |
| [GO redundancy reduction](#go-redundancy-reduction) | Resnik matrix agreement and timing, representative selection and recovery of original terms |
| [ORA, GSEA and plot reuse](#ora-gsea-and-plot-reuse) | [ORA speed](#ora-compute-time) · [ORA across studies](#single-call-ora-across-studies) · [GSEA speed](#gsea-compute-time) · [Agreement](#result-agreement) · [Plot reuse](#plot-reuse-timing) · [Optimization preview](#enrichment-optimization-preview) |
| [Single-cell pseudobulk](#single-cell-pseudobulk) | Gene-by-cell-type agreement with method-specific reference results |

## Gene identifier conversion

### A mixed human and mouse challenge

Each species had 400 inputs with one reference Entrez ID. The four input classes had 100 records each: current symbols, previous symbols, unique aliases and Ensembl gene IDs. A success required returning the one reference ID as a unique result. The benchmark retained unresolved and failed queries in the denominator.

<!-- benchmark-id-challenge -->

| Configuration | Human, correct of 400 | Mouse, correct of 400 |
| --- | ---: | ---: |
| Genekitr 2.0.0 `transId()` | **395** | **398** |
| AnnotationDbi / clusterProfiler `bitr()`, direct keys | 180 | 178 |
| Same OrgDb, official symbol first with alias fallback | 344 | 313 |
| NCBI Gene, local frozen lookup | 343 | 313 |
| MyGene.info, symbol and alias candidates combined | 344 | 306 |
| g:Convert, configured Entrez query | 132 | 147 |
| Ensembl BioMart, earlier archived queries | 230 | 297 |
| DAVID, earlier archived first pass | 181 | 187 |
| bioDBnet, earlier archived first pass | 331 | 287 |

Local OrgDb configurations used AnnotationDbi 1.74.0, clusterProfiler 4.20.0, org.Hs.eg.db 3.23.1 and org.Mm.eg.db 3.23.0. Genekitr 2.0.0 reproduced the scores on the 2 December 2026 annotation snapshot. HGNC and MGI informed both that reference and the challenge labels. These counts measure recovery on this deliberately mixed panel. The online configurations used different query dates and namespace handling, and some mouse requests were incomplete. [Public ID sources and lookup methods](#benchmark-sources)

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

We timed Genekitr **2.0.0** and clusterProfiler 4.22.1 `bitr()` on an arm64 Mac with local references loaded. Medians are from six alternating rounds and include returning aligned results. The 100,000-row batches repeat features from the two source matrices. The mixed batches include Genekitr's mapping audit.

| Input | Genekitr | clusterProfiler `bitr()` |
| --- | ---: | ---: |
| Human, 480 mixed IDs | 0.601 s | 0.515 s |
| Mouse, 480 mixed IDs | 0.405 s | 0.347 s |
| Human, 100,000 symbols | 1.026 s | 0.528 s |
| Mouse, 100,000 Ensembl IDs | 0.520 s | 0.115 s |

Genekitr processed each mixed batch in one call. The `bitr()` route split the inputs by known namespace and returned aligned rows. The human 100,000-symbol comparison allowed an OrgDb alias fallback. [Lookup timing (CSV)](../site/examples/benchmarks/id-lookup-timing.csv) · [Use original IDs and inspect mapping decisions](GENE_IDS.md)

## GO redundancy reduction

### Resnik matrix speed and agreement

We timed Genekitr **2.0.0** and GOSemSim 2.38.3 on the same ontology ancestor lists and information content. Nine alternating rounds of ten calls on arm64 macOS measured fresh matrix computation and rounding to three decimal places.

| GO biological process input | Genekitr | GOSemSim | Ratio of elapsed times | Identical matrix cells |
| --- | ---: | ---: | ---: | ---: |
| Human PBMC3k, 410 terms | 0.7 ms | 109.8 ms | 156.9× | 168,100 / 168,100 |
| Mouse liver GSE288486, 500 terms | 0.8 ms | 140.4 ms | 175.5× | 250,000 / 250,000 |

With each package's own information content, default representative assignments agreed on 410 of 410 human terms and 498 of 500 mouse terms in a separate pipeline comparison against GOSemSim plus rrvgo 1.24.0. The timed matrix ratios above describe the shared-input calculation. Genekitr 2.0.0 reproduced both archived Genekitr matrices and all 910 archived Genekitr assignments using GO.db 3.23.1, org.Hs.eg.db 3.23.1 and org.Mm.eg.db 3.23.0. [Matrix timing and agreement (CSV)](../site/examples/benchmarks/go-resnik-matrix.csv) · [Data and comparator references](#benchmark-sources)

### Which evidence stays visible in ten terms?

In a ten-term display benchmark, each of 34 mouse expression signatures from MSigDB 2026.1.Mm withheld approximately 20% of its genes before ORA. The outcome is the mean percentage of those held-out genes covered by the combined members of the ten displayed terms. Each strategy received the same ORA table. Genekitr 2.0.0 reproduced the 34 default and 34 protected term lists with a Resnik threshold of 0.3. The comparison used simplifyEnrichment 2.5.1 binary cut, aPEAR 1.0.0 hierarchical clustering, GOSemSim 2.38.3 with rrvgo 1.24.0 selection rules, and a WebGestaltR weighted set-cover implementation.

<!-- benchmark-go-display-budget -->

> **Held-out recall is like hiding a few answer cards.** The analysis uses the genes you leave in view. If you hide 20 and the ten displayed pathways recover 10 of them, recall is 50%. The second panel counts all the genes those ten pathways cover, counting any shared gene just once.
>
> **Where do the bootstrap lines come from?** Write each expression signature on a card. Draw a card, put it back, and keep drawing until you have as many cards as you started with. Recalculate the mean each time you do this. The line shows the middle 95% of those recalculated means. To compare two methods, draw the same cards for both and recalculate their difference.

| Selection strategy | Held-out recall | Mean genes in term union |
| --- | ---: | ---: |
| Genekitr | **29.22%** | 1,510 |
| Genekitr with protection | 25.87% | 1,135 |
| GOSemSim + rrvgo rules | 29.65% | 1,499 |
| simplifyEnrichment binary cut | 27.49% | 1,463 |
| aPEAR hierarchical | 28.01% | 1,465 |
| WebGestaltR weighted set cover | 34.73% | 2,011 |
| Adjusted P only | 25.54% | 1,143 |

At ten displayed terms, Genekitr recovered **3.68 percentage points** more held-out genes than adjusted P ranking (paired 95% interval 1.38–6.04). WebGestaltR weighted set cover had the highest recall (34.73%) and selected terms with the largest union (2,011 distinct genes on average, compared with 1,510 for Genekitr). Weighted set cover rewards each term for adding training hits that the selected terms have yet to cover. [WebGestalt method](https://pmc.ncbi.nlm.nih.gov/articles/PMC6602449/)

In a follow-up that also capped each list at the default Genekitr member count for that signature, the weighted-hit candidate and the evidence-density candidate reached 28.90% and 29.08% recall, respectively, compared with 29.22% for the default. The weighted-hit candidate uses local exchanges under the cap. On a separate evaluation panel of 94 human studies with five holdouts each, evidence-density selection reached 35.00% and the default reached 35.12% (paired difference −0.11 points, 95% interval −0.33 to +0.08). A post-hoc diagnostic that equalized candidate gene counts also found lower expected recall for Genekitr than for adjusted P ranking. [Fixed-budget follow-up (CSV)](../site/examples/benchmarks/go-budget-followup.csv)

[Recall, term-member counts and selection times (CSV)](../site/examples/benchmarks/go-display-budget.csv) · [Simplify GO terms](ENRICHMENT.md#reduce-go-redundancy)

### Recover the original term after simplification

In 92 mouse immune-stimulation signatures containing a predefined response term, both default and protected grouping let `viewGO()` recover the original ID, statistics and hits in 92 of 92 cases. The predefined label was absent from 130 nonempty inputs, and neither mode returned a match for those labels. Among 91 longer signatures, the exact target was visible in the first ten representatives before any refill in 9 default outputs and 35 protected outputs. This compares known-term lookup and display choices for the published GSE202186 signatures. [Original term lookup](ENRICHMENT.md#find-a-go-term-after-simplification) · [GSE202186](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202186)

## Compare ORA and GSEA tools

We ran **Genekitr 2.0.0** alongside other local enrichment tools on shared inputs. The comparison uses 12 ORA workloads and four GSEA rankings drawn from public studies and the Genekitr example. Some workloads share a study. Every route received the same term membership, gene identifiers and 10–500 gene-set size limits within each workload. ORA used the same annotated background and foreground. GSEA used the full ranked list with weight 1. Ties were resolved once before passing the ranks to any tool. [Input sizes (CSV)](../site/examples/benchmarks/enrichment-multitool-workloads.csv) · [Study and software sources](#benchmark-sources) · [Latest candidate timing](#updated-enrichment-performance)

> **The median is the run in the middle.** Suppose five runs take 10, 11, 12, 13 and 60 milliseconds. The median is 12 milliseconds. Even if a background task stalls one run, the median gives you a feel for what a typical run was like in this test.

### Updated enrichment performance

**Genekitr 2.0.0 optimization candidate (`d09c3a1`).** This follow-up uses the same 12 ORA workloads and four GSEA rankings as the 2.0.0 release benchmark below. The tested comparators were clusterProfiler 4.22.1, GSEApy 1.3.2, fgsea 1.40.0, WebGestaltR 1.0.1 and hypeR 2.11.1. Timings are medians on the same Apple silicon Mac with R 4.6.2 or Python 3.12.16. [Input sizes (CSV)](../site/examples/benchmarks/enrichment-multitool-workloads.csv) · [Benchmark sources](#benchmark-sources)

::: {.example-figure}
![Built-in Reactome workload. Each point is the comparator median divided by the Genekitr median. The reference line marks equal time. There were six warm rounds and three new sessions for the first ORA result.](../site/examples/benchmarks/enrichment-candidate-reactome.svg){fig-alt="For Reactome, GSEApy and Genekitr have similar warm single-call ORA times. Genekitr leads clusterProfiler and GSEApy for 12 ORA foregrounds, the first ORA result, and multilevel GSEA. Direct fgsea has the shortest GSEA time."}
:::

[Figure PDF](../site/examples/benchmarks/enrichment-candidate-reactome.pdf) · [Figure data (CSV)](../site/examples/benchmarks/enrichment-candidate-reactome.csv)

#### Candidate ORA timing

| Built-in Reactome workload | Genekitr | clusterProfiler | GSEApy |
| --- | ---: | ---: | ---: |
| Warm single call | 17.19 ms | 21.81 ms | **16.83 ms** |
| Load package to first result | **325.0 ms** | 1,763.0 ms | 614.1 ms |
| 12 foregrounds with setup | **62.7 ms** | 229.7 ms | 240.9 ms |

Across 12 warm single-call workloads, Genekitr had a shorter median on **8/12** against clusterProfiler, **4/12** against GSEApy and **12/12** against the local WebGestaltR engine. It also led hypeR on all four workloads tested with that tool. Genekitr led both clusterProfiler and GSEApy from package load to the first ORA result in all three new sessions for each of two workloads.

The 12-foreground comparison includes one reference setup. Genekitr used a prepared reference and one grouped call, clusterProfiler reused a GSON object in 12 calls, and GSEApy reused its pathway dictionary in 12 calls. Genekitr took 39.0 ms on HIRIS and 39.7 ms on Crowell with the same grouped route. On the small Trevino OPC workload, GSEApy took 20.0 ms and Genekitr took 21.9 ms with its fastest tested route, a prepared reference and 12 calls. The cold timings exclude interpreter startup and reading inputs. Warm timings use six interleaved rounds, with four for hypeR. [All timing medians (CSV)](../site/examples/benchmarks/enrichment-candidate-timing-summary.csv) · [Per-round timings (CSV)](../site/examples/benchmarks/enrichment-candidate-timings.csv) · [Paired timings and intervals (CSV)](../site/examples/benchmarks/enrichment-candidate-timing-pairs.csv)

#### Candidate multilevel GSEA timing

| Ranking | Genekitr auto | Genekitr 4 | clusterProfiler | GSEApy 4 | fgsea 4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Trevino OPC | 0.45 s | 0.36 s | 0.71 s | 0.43 s | **0.30 s** |
| HIRIS CD14 | 0.59 s | 0.60 s | 1.98 s | 1.72 s | **0.55 s** |
| Crowell excitatory neurons | 0.78 s | 0.96 s | 2.93 s | 1.71 s | **0.72 s** |
| Built-in Reactome | 1.87 s | 1.84 s | 12.17 s | 7.62 s | **1.78 s** |

Genekitr on automatic settings led clusterProfiler on **4/4** medians and **22/24** paired runs. At four workers, Genekitr led GSEApy on **4/4** medians and **22/24** runs. Direct fgsea was faster than Genekitr at four workers in **24/24** runs. Automatic mode used one worker for Trevino OPC and four for the other rankings. With a single worker, Genekitr led clusterProfiler on 4/4 medians and GSEApy on 3/4.

All multilevel runs used gene-set sizes 10–500, weight 1, sample size 101, 1,000 initial permutations and a P-value floor of $10^{-10}$. The four-worker condition uses four R fork workers or four GSEApy threads. The clusterProfiler route used its single-worker multilevel interface. Fixed-permutation timings are listed separately in the CSV. [Timing data (CSV)](../site/examples/benchmarks/enrichment-candidate-timing-summary.csv) · [Paired timings and intervals (CSV)](../site/examples/benchmarks/enrichment-candidate-timing-pairs.csv)

#### Candidate result agreement

In ORA, all **3,177** hit terms across the 12 workloads agreed with the independent calculation on hit members and the common BH decision. The benchmark also records each tool's native adjustment, including hypeR's two-significant-digit raw P values.

Against direct multilevel fgsea, Genekitr matched ES, NES, nominal P, BH and leading-edge genes on **17,748/17,748** pathway results across the four rankings and six rounds. After recalculating BH over the shared pathways, clusterProfiler and GSEApy differed from direct fgsea on 200 and 209 decisions, respectively. All three comparisons matched leading-edge sets on the same 17,748 results. [ORA agreement (CSV)](../site/examples/benchmarks/enrichment-candidate-ora-accuracy.csv) · [GSEA agreement (CSV)](../site/examples/benchmarks/enrichment-candidate-gsea-accuracy.csv)


### ORA P values and overlap

| Tool | Hit terms returned | Matching genes | Matching raw P | Common BH differences | Native adjustment differences |
| --- | --- | --- | --- | --- | --- |
| Genekitr 2.0.0 | 3,177/3,177 | 3,177/3,177 | 3,177/3,177 | 0 | 0 |
| clusterProfiler 4.22.1 | 3,177/3,177 | 3,177/3,177 | 3,177/3,177 | 0 | 0 |
| GSEApy 1.3.2 | 3,177/3,177 | 3,177/3,177 | 3,177/3,177 | 0 | 0 |
| hypeR 2.11.1 | 3,177/3,177 | 3,177/3,177 | 3/3,177 | 0 | 17 |
| WebGestaltR 1.0.1 | 3,177/3,177 | 3,177/3,177 | 3,177/3,177 | 0 | 17 |

hypeR reports two significant digits. After rounding the reference the same way, 3,177/3,177 values agreed. WebGestaltR used its local ORA engine. The full entry point requests an online organism list.

The reference calculates the one-sided hypergeometric tail directly from the counts and cross-checks it with Fisher's exact test. P values agree when their absolute difference is at most $10^{-13}$ or their relative difference is at most $10^{-9}$. The common BH comparison adjusts the P values over each workload's returned hit terms. Native adjustments can include zero-hit terms and can therefore give different decisions at BH ≤ 0.05. [Per-workload P values, overlaps and BH decision counts (CSV)](../site/examples/benchmarks/enrichment-multitool-ora-agreement.csv)

### GSEA scores, leading edges and significance

The independent reference computes the weighted running sum directly. The enrichment score (ES) and leading edge come from its extremum. The leading edge is the set of genes contributing to that peak or trough. The normalized enrichment score (NES) and nominal P value also depend on the estimated null distribution.

The four multilevel routes used sample size 101, 1,000 initial permutations and a P-value floor of $10^{-10}$. The fixed-permutation routes used 1,000 permutations. The same integer seeds were supplied where supported. Different implementations can draw different random samples. A zero reported by a fixed-permutation route reflects finite sampling resolution. The table gives the maximum absolute ES difference from the floating-point reference. Leading-edge members are compared as sets. The CSV records ES matches at $10^{-10}$ and includes a second calculation with the integer weights used by fgsea.

| Tool | Sampling | Finite nominal P | Max ES difference | Leading-edge matches | BH differences vs fgsea |
| --- | --- | --- | --- | --- | --- |
| Genekitr 2.0.0 | Multilevel | 11,832/11,832 | 3.3e-06 | 11,832/11,832 | 0/11,832 |
| clusterProfiler 4.22.1 | Multilevel | 11,832/11,832 | 3.3e-06 | 11,832/11,832 | 113/11,832 |
| fgsea 1.40.0 | Multilevel | 11,832/11,832 | 3.3e-06 | 11,832/11,832 | — |
| GSEApy 1.3.2 | Multilevel | 11,832/11,832 | 8.9e-16 | 11,832/11,832 | 120/11,832 |
| fgsea 1.40.0 | Fixed permutations | 11,832/11,832 | 3.3e-06 | 11,832/11,832 | — |
| GSEApy 1.3.2 | Fixed permutations | 11,832/11,832 | 8.9e-16 | 11,832/11,832 | 355/11,832 |

The counts combine four rankings and four seeds. Genekitr matched direct multilevel fgsea on **11,832/11,832** common nominal P values and **11,832/11,832** common NES values. fgsea rounds the weights to integers. Repeating that rule in the independent calculation gave 11,832/11,832 Genekitr ES matches within 10⁻¹⁰.

Agreement with direct fgsea is evaluated within each method family. Genekitr and direct fgsea share a computational engine. BH decisions use nominal P values on the intersection of pathways with finite P values for each pair. A tool's native FDR, such as permutation-based FDR, answers a different statistical question. [Per-ranking and per-seed agreement (CSV)](../site/examples/benchmarks/enrichment-multitool-gsea-agreement.csv) · [BH stability across four seeds (CSV)](../site/examples/benchmarks/enrichment-multitool-gsea-seed-stability.csv)

### Recovery of known signals

We generated ten paired null and signal rankings using 800 mock genes in 32 disjoint sets. Two sets were shifted up and two down by 1.8 on the score scale. ORA tested the top 50 ranks and was scored against the two upward signals. GSEA was scored against all four shifts, including their directions. We adjusted nominal P values with BH across the 32 eligible sets. A zero-hit ORA set has P = 1. These tests measure recovery and false calls for this constructed signal and noise. The real-input comparison measures statistical agreement.

| Analysis | Tool and method | Detected / planted | False calls in signal runs | Null runs with a call |
| --- | --- | --- | --- | --- |
| ORA | Genekitr | 20/20 | 0 | 0/10 |
| ORA | clusterProfiler | 20/20 | 0 | 0/10 |
| ORA | GSEApy | 20/20 | 0 | 0/10 |
| ORA | hypeR | 20/20 | 0 | 0/10 |
| ORA | WebGestaltR | 20/20 | 0 | 0/10 |
| GSEA | Genekitr (Multilevel) | 40/40 | 0 | 0/10 |
| GSEA | clusterProfiler (Multilevel) | 40/40 | 0 | 0/10 |
| GSEA | fgsea (Multilevel) | 40/40 | 0 | 0/10 |
| GSEA | GSEApy (Multilevel) | 40/40 | 0 | 0/10 |
| GSEA | fgsea (Fixed permutations) | 40/40 | 1 | 0/10 |
| GSEA | GSEApy (Fixed permutations) | 40/40 | 0 | 2/10 |
| GSEA | Broad GSEA (Fixed permutations) | 40/40 | 0 | 1/10 |

[Per-seed recovery and false calls (CSV)](../site/examples/benchmarks/enrichment-multitool-planted-runs.csv)

### Time to a result and peak memory

Warm runs used four interleaved rounds per route and workload, after a warm-up call. ORA rounds used eight calls, with one call per round for hypeR because of its longer call time. GSEA used one call per round. Timings include constructing each route’s native returned object. For first-result timings we used three new processes per route on the Trevino OPC example (54 eligible sets). The measurement adds the time to import or load the package to the time of the first call. Interpreter startup and input preparation are outside that measurement. Peak memory is the process's maximum resident set size, including its runtime, package and input. The tests used an Apple M5 Pro and macOS 27.0, with R 4.6.2 or Python 3.12.16 and one worker.

| Tool | Fastest warm workloads | OPC warm | OPC load + first | OPC peak RSS |
| --- | --- | --- | --- | --- |
| Genekitr | 0/12 | 6.8 ms | 301.0 ms | 146 MiB |
| clusterProfiler | 2/12 | 3.4 ms | 1,715.0 ms | 595 MiB |
| GSEApy | 10/12 | 1.3 ms | 601.3 ms | 158 MiB |
| hypeR | 0/12 | 235.0 ms | 709.0 ms | 249 MiB |
| WebGestaltR | 0/12 | 6.1 ms | 477.0 ms | 271 MiB |

Genekitr was faster in 0 of 48 paired warm ORA rounds against clusterProfiler. On OPC, clusterProfiler took **5.70×** as long as Genekitr from package loading to the first ORA result. The next table gives GSEA warm medians for all four rankings.

| GSEA route | OPC | HIRIS | Crowell | Reactome |
| --- | --- | --- | --- | --- |
| Genekitr (Multilevel) | 0.464 s | 1.161 s | 1.573 s | 5.955 s |
| clusterProfiler (Multilevel) | 0.728 s | 2.025 s | 2.965 s | 12.229 s |
| fgsea (Multilevel) | 0.425 s | 1.101 s | 1.341 s | 5.369 s |
| GSEApy (Multilevel) | 0.449 s | 1.733 s | 1.717 s | 7.537 s |
| fgsea (Fixed permutations) | 0.095 s | 0.200 s | 0.222 s | 0.253 s |
| GSEApy (Fixed permutations) | 1.548 s | 4.403 s | 15.010 s | 43.178 s |

For warm multilevel GSEA, Genekitr had a shorter median than clusterProfiler on 4/4 rankings, than GSEApy on 3/4 and than direct fgsea on 0/4. On OPC, median time from loading to the first GSEA result was 1.083 s for Genekitr and 2.479 s for clusterProfiler. Median peak RSS was 350 and 562 MiB, respectively.

::: {.example-figure}
![Trevino OPC timings on a common logarithmic axis. Dots show medians and line segments span the first to third quartiles. Four warm rounds and three first-result rounds.](../site/examples/benchmarks/enrichment-multitool-figure.svg){fig-alt="Three dot plots compare warm ORA, time from loading to the first ORA result, and warm GSEA. Values appear in the adjacent tables."}
:::

[PDF](../site/examples/benchmarks/enrichment-multitool-figure.pdf) · [Plot data (CSV)](../site/examples/benchmarks/enrichment-multitool-figure.csv)

Broad GSEA 4.4.0 ran the same ranks and 1,000 fixed permutations. The four-round median includes launching Java and writing the report. ES matches use absolute tolerance 5.1 × 10⁻⁷ or relative tolerance 2 × 10⁻⁶.

| Ranking | CLI to report | Peak RSS | Finite nominal P | ES matches |
| --- | --- | --- | --- | --- |
| Crowell | 14.120 s | 790 MiB | 3156 | 3156 |
| HIRIS CD14 | 7.067 s | 505 MiB | 2716 | 2716 |
| Reactome | 33.667 s | 4108 MiB | 5744 | 5744 |
| Trevino OPC | 2.955 s | 596 MiB | 216 | 216 |

[Broad GSEA CSV](../site/examples/benchmarks/enrichment-multitool-broad-runs.csv)

The local WebGestaltR GSEA route failed on the matched input in preflight. Its local ORA route completed.

[Software versions (CSV)](../site/examples/benchmarks/enrichment-multitool-versions.csv) · [All workloads, medians and quartiles (CSV)](../site/examples/benchmarks/enrichment-multitool-timing-summary.csv) · [Per-round timings and memory (CSV)](../site/examples/benchmarks/enrichment-multitool-timing-runs.csv) · [Paired timing ratios (CSV)](../site/examples/benchmarks/enrichment-multitool-timing-ratios.csv)

## ORA, GSEA and plot reuse

Genekitr **2.0.0** was timed against [clusterProfiler 4.22.1](https://bioconductor.org/packages/release/bioc/html/clusterProfiler.html) and [fgsea 1.40.0](https://bioconductor.org/packages/release/bioc/html/fgsea.html), the stable releases in Bioconductor 3.24 on 22 December 2026. The clusterProfiler routes used [enrichit 0.2.8](https://stat.ethz.ch/CRAN/web/packages/enrichit/index.html). The full version list also includes the scoring and plotting dependencies used on that machine. [Software versions (CSV)](../site/examples/benchmarks/enrichment-versions.csv)

The tests used two rankings (OPC and GluN2) from GSE162170 with Hallmark and four GO sets, plus a frozen human Reactome 2026.2.Hs collection. The inputs and their gene IDs were prepared in memory before timing. Runs used one R process on an Apple M5 Pro Mac mini, macOS 27.0 and R 4.6.2. The tables report elapsed time after warm-up. Package loading, data retrieval and identifier conversion with an external annotation reference were outside the timing. The package calls include constructing their returned results. [GSE162170](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162170) · [Median and interquartile range (CSV)](../site/examples/benchmarks/enrichment-speed.csv) · [Per-round timings (CSV)](../site/examples/benchmarks/enrichment-speed-runs.csv)

### ORA compute time

The table below measures one foreground after warm-up. See [ORA across studies](#single-call-ora-across-studies) for package loading, first use and the complete agreement check. For many foregrounds against a shared background, Genekitr 2.0.0 ran about **3.0× as fast** as `compareCluster()` in a separate 12-group Reactome workload. The [repeated ORA comparison](#repeated-ora) breaks out preparation and query costs for both tools.

Genekitr used `genORA()` and clusterProfiler used `enricher()`. Each route used the same 200 foreground IDs, ranked IDs as the background, and gene-set size limits of 10–500. The table shows the median time per call in milliseconds across eight alternating batches of 16 calls. Both routes returned the hit-containing terms with permissive reporting cutoffs.

| Input | Background IDs | Genekitr | clusterProfiler |
| --- | ---: | ---: | ---: |
| OPC | 13,171 | 17.1 | 4.0 |
| GluN2 | 14,569 | 18.5 | 4.1 |
| Reactome | 18,591 | 65.3 | 30.4 |

### Single-call ORA across studies

The cross-study benchmark used **12 workloads**, including nine from four RNA sequencing studies and two from independent microarray cohorts. Kang, HIRIS-Atlas and Crowell were held out of performance development. Multiple contrasts or collections from the same study count as one study. The remaining workload is the original `geneList` example. Both tools received the same top 200 genes, background, term membership and 10–500 gene-set size limits. Inputs were already in memory and the reporting cutoffs retained every pathway with a hit. Calls included constructing the returned table. Runs used one Apple M5 Pro, macOS 27.0, R 4.6.2, clusterProfiler 4.22.1 and enrichit 0.2.8. [Workloads and collection sizes (CSV)](../site/examples/benchmarks/ora-cohorts-workloads.csv) · [Study sources](#benchmark-sources)

#### First ORA result in a new R session

Starting with `library()` and ending when the first ORA table was available, **Genekitr 2.0.0 was 4.6–4.7× as fast** as clusterProfiler in the four Reactome workloads below. The unreleased candidate was **5.0–5.4× as fast**. Each tool ran in a separate R process for each of six paired trials per workload. Both Genekitr builds finished sooner in all 24 pairs. Counted from the point when both packages were already loaded, the first `enricher()` call took 22.5–35.0 ms and the first Genekitr 2.0.0 call took 120.0–143.5 ms. The package-loading stage accounted for the difference in total time. R process launch and input preparation were outside the timer. The timing file also includes a six-round replay of the original `geneList` example.

| Study | Genekitr 2.0.0 | Candidate | cluster<wbr>Profiler |
| --- | ---: | ---: | ---: |
| Trevino | 0.400 s | 0.359 s | 1.821 s |
| Kang PBMC | 0.391 s | 0.350 s | 1.802 s |
| HIRIS-Atlas | 0.397 s | 0.350 s | 1.800 s |
| Crowell | 0.380 s | 0.331 s | 1.779 s |

<!-- benchmark-ora-startup -->

[Per-process loading and first-call timings (CSV)](../site/examples/benchmarks/ora-cohorts-startup-runs.csv) · [Medians and paired timing intervals (CSV)](../site/examples/benchmarks/ora-cohorts-summary.csv)

#### Warm single calls from raw gene sets

We used eight independent process pairs per workload. After a warm-up call in each process, four blocks of three calls were timed. Each call started from the original membership table and rebuilt its result. Across the 12 workloads, the Genekitr candidate took **27–55% less time** than Genekitr 2.0.0 and `enricher()` had the lowest median among the full package routes for every workload. The candidate assembles pathway membership only for terms with a foreground hit, while retaining the complete membership and provenance for reported terms.

We counted a stable lead when the median paired elapsed-time ratio was at most 0.95, the upper bound of its 95% interval from 10,000 paired bootstrap resamples was below 1, and at least seven of eight warm pairs or five of six first-use pairs were faster. The OpenSSL checksum prototype passed that warm criterion on one workload, Crowell excitatory neurons (16.6 vs 18.7 ms), and is listed as an experiment. In a separate shared-background workload, Genekitr 2.0.0 processed 12 Reactome groups in **119.0 ms** and `compareCluster()` took **354.5 ms**. [Shared-background comparison](#repeated-ora)

<details class="result-details">
<summary>See all 12 warm timings in milliseconds</summary>

| Input | Genekitr 2.0.0 | Candidate | cluster<wbr>Profiler |
| --- | ---: | ---: | ---: |
| geneList · Reactome | 63.3 | 39.3 | 30.7 |
| Trevino OPC · Hallmark + GO | 16.6 | 10.4 | 3.7 |
| Trevino GluN2 · Hallmark + GO | 17.6 | 11.4 | 3.8 |
| Trevino OPC · Reactome | 60.4 | 41.8 | 26.5 |
| Kang · Hallmark | 8.8 | 5.8 | 3.0 |
| Kang · Reactome | 52.1 | 37.1 | 18.8 |
| HIRIS · Hallmark | 8.8 | 6.1 | 3.0 |
| HIRIS · Reactome | 52.7 | 38.1 | 18.7 |
| Crowell excitatory neuron · Reactome | 35.8 | 20.2 | 18.7 |
| Crowell astrocyte · Reactome | 32.3 | 20.0 | 16.3 |
| GSE27262 · Reactome | 65.2 | 40.4 | 30.2 |
| GSE66272 · Hallmark | 20.6 | 9.1 | 4.2 |

</details>

[Warm per-block timings (CSV)](../site/examples/benchmarks/ora-cohorts-warm-runs.csv) · [Medians and paired timing intervals (CSV)](../site/examples/benchmarks/ora-cohorts-summary.csv)

#### Which ORA results agree?

Genekitr 2.0.0 and `enricher()` agreed on all **3,177** raw P values, BH-adjusted P values, BH 0.05 calls, hit counts and hit membership. The independent checks recomputed every row with the hypergeometric test and verified 192 terms with a one-sided Fisher test. The candidate reproduced the full Genekitr 2.0.0 return objects byte for byte, including ID audits and provenance. Another 72 foreground-size and cutoff checks reproduced the release outputs, including eight inputs with zero reported terms.

The two q-value estimators gave different values in all 3,177 rows. Applying a q-value threshold of 0.15 by itself would give different decisions on 609 of those rows. Compare BH-adjusted P values for the shared benchmark endpoint and record each tool's q-value rule when interpreting q-filtered output. [Per-workload agreement, including q values (CSV)](../site/examples/benchmarks/ora-cohorts-agreement.csv)

### GSEA compute time

On Reactome, Genekitr 2.0.0 took about half the time of clusterProfiler GSEA. The direct fgsea call had the shortest elapsed time.

The timed calls were `genGSEA()`, `fgseaMultilevel()` and clusterProfiler `GSEA()`. Each route used a weighting exponent of 1, gene-set size limits of 10–500, seed 1, 1,000 initial permutations, multilevel sample size 101 and a P-value floor of 1e-10. Genekitr and direct fgsea used a serial worker. The clusterProfiler route uses its own multilevel engine with adaptive mode off. Direct fgsea receives the input as a prepared pathway list and returns engine statistics. Medians are in seconds across six alternating runs.

| Input | Genekitr | fgsea | cluster<wbr>Profiler |
| --- | ---: | ---: | ---: |
| OPC | 0.476 | 0.390 | 0.680 |
| GluN2 | 0.967 | 0.891 | 1.638 |
| Reactome | 5.811 | 5.173 | 11.544 |

### Result agreement

> **How can the same P values lead to different q values?** BH adjustment uses how many tests you ran and how their P values rank. Storey q values also estimate how many tests are likely to have no real signal, and the settings for that step can differ. For a fair comparison, line up the same statistical quantity from both tools.

- **ORA.** All 569 matched terms agreed on hit membership, hit counts, raw P and BH-adjusted P values. Storey q values differed across all 569 rows. Genekitr tries the default `qvalue()` estimation first, while enrichit 0.2.8 uses `lambda = 0.05`.
- **GSEA.** Genekitr matched direct fgsea on all 1,544 estimable statistical rows and their 1,544 leading-edge sets. Among 1,544 rows comparable with clusterProfiler, 1,544 agreed on NES direction, 1,544 on leading-edge membership, and 1,537 on the BH 0.05 call.

[Per-dataset agreement (CSV)](../site/examples/benchmarks/enrichment-agreement.csv) · [ORA field-level agreement (CSV)](../site/examples/benchmarks/enrichment-ora-agreement.csv)

[Cross-study ORA agreement](#which-ora-results-agree) checks the same fields on 12 additional workloads.

### Plot reuse timing

Drawing the same three Reactome pathways to PDF with `plotGSEA()` took a median **0.587 s** from the saved Genekitr result and **6.610 s** after recomputing it. Both routes used the same plotting call and the same open PDF device. [Enrichment workflow](ENRICHMENT.md) · [Figures that reuse analysis results](PANELS.md)

### Enrichment optimization preview

**Development measurements.** We re-ran Genekitr 2.0.0 beside an unreleased optimization candidate on the same frozen inputs and machine as above. The candidate reduces repeated ID processing and assembles ORA output after filtering. Both builds use the same statistical settings. The table reports Reactome medians from the new paired runs after warm-up. Single ORA used 12 rounds of 12 calls, grouped ORA used six rounds of two calls, and GSEA used six rounds of one call.

| Workflow | Genekitr 2.0.0 | Candidate | cluster<wbr>Profiler |
| --- | ---: | ---: | ---: |
| Single ORA | 64.8 ms | 49.0 ms | 31.0 ms |
| ORA, 12 groups | 124.3 ms | 107.5 ms | 378.8 ms |
| GSEA, serial | 5.929 s | 5.347 s | — |

Single ORA took about 24% less time in the candidate. In this test, `enricher()` still had the shortest single-call time. For grouped ORA we ran `genORA()` with 12 overlapping foregrounds of 200 genes each on one shared Reactome collection and background. The 2.0.0 run was **3.05× as fast** as `compareCluster(fun = enricher)`, and the candidate was **3.52× as fast**, measured by the ratio of elapsed times. The groups were constructed to test throughput on a shared annotation.

Profiling the serial Reactome run placed about 93% of GSEA samples inside fgsea. The **four-process GSEA prototype** used the fgsea engine through its BiocParallel interface. Reactome took **2.273 s**, giving a **2.35× speedup** over the serial candidate and **2.61×** over serial Genekitr 2.0.0. With the smaller OPC input, the candidate ran in 0.417 s on one process and 0.412 s on four. In a separate direct fgsea test, the Reactome medians for one, two and four processes were 5.154, 2.941 and 2.057 s. The prototype's four-process setting was used inside the benchmark. [fgsea parallel execution](https://bioconductor.org/packages/release/bioc/vignettes/fgsea/inst/doc/fgsea-tutorial.html)

**Result agreement.** Across OPC, GluN2 and Reactome, the candidate matched the 2.0.0 return objects exactly for **569 ORA terms** and **1,544 GSEA pathways**, including statistical fields, leading-edge genes and available provenance. The four-process GSEA prototype also matched those return objects. All **5,112** group-by-pathway rows matched the 2.0.0 grouped result, and agreed with clusterProfiler on raw P values and hit membership. All 36 direct fgsea worker checks matched the serial results and preserved the caller's random state. The candidate passed 182 existing targeted test assertions plus checks on 75 ORA edge cases and six ID-mapping scenarios. These checks measure preservation of the analysis results on the tested inputs.

[Paired timing medians (CSV)](../site/examples/benchmarks/enrichment-optimization-summary.csv) · [Direct fgsea worker timings and checks (CSV)](../site/examples/benchmarks/enrichment-optimization-workers.csv) · [Full-object agreement (CSV)](../site/examples/benchmarks/enrichment-optimization-agreement.csv)

#### Repeated ORA

When several foregrounds share a collection and background, an unreleased Genekitr candidate reuses the eligible pathways and the original collection checksum. Each query still returns the ID audit, statistical fields and provenance. The comparison also prebuilt a GSON object for clusterProfiler, using gson 0.2.0. Preparation runs once. Calls use one R process and hold the background, 200-gene foreground size and gene-set size limits fixed. Single-query medians use 24 interleaved rounds of six calls. The 12-group check uses 16 rounds of two calls.

| Reactome | Genekitr<br>candidate | cluster<wbr>Profiler |
| --- | ---: | ---: |
| Prepare once | 52.8 ms | 0.3 ms |
| One foreground | 8.8 ms | 27.5 ms |
| 12 groups | 65.0 ms | 338.2 ms |

A Reactome query after preparation was **3.15× as fast** in Genekitr (paired bootstrap 95% interval 3.09–3.17×). For 12 prepared groups Genekitr was **5.16× as fast**. With these medians, the one-time setup pays off after about 3 foregrounds. For a single call with no reusable preparation, Genekitr 2.0.0, the candidate and `enricher()` took 61.6, 45.8 and 29.3 ms. For 12 groups including tool setup, the corresponding times were 119.0, 101.0 and 354.5 ms, using `compareCluster()` for the comparator. On the smaller OPC and GluN2 inputs, clusterProfiler was faster even after both tools prepared their inputs.

We rotated 12 constructed foregrounds on each of OPC, GluN2 and Reactome. Across 36 inputs, all 6,049 reported ORA rows and their full serialized objects matched Genekitr 2.0.0. The 5,112 group-by-pathway results also matched. For the same rows, clusterProfiler agreed on raw and BH-adjusted P values, hit counts and hit membership. The default and candidate Genekitr settings retained their q-value calculation.

[Median timings and interquartile ranges (CSV)](../site/examples/benchmarks/ora-reference-timings.csv) · [Paired timing ratios (CSV)](../site/examples/benchmarks/ora-reference-ratios.csv)

## Single-cell pseudobulk

We ran Genekitr **2.0.0** with `cellDE(compare = TRUE)` on frozen human Kang PBMC and mouse Crowell pseudobulk counts. For each cell type, the three methods shared the donor design and prefilter. On 10,261 human and 27,130 mouse gene-by-cell-type rows, the effects and P values matched the method-specific reference fits to within 5 × 10⁻¹⁴. The 17 unavailable mouse DESeq2 P values were reproduced. Turning on comparison preserved the edgeR statistics and sample coverage. The method versions were edgeR 4.10.7, limma 3.68.5 and DESeq2 1.52.0. [Single-cell workflow](INPUT_DIAGNOSTICS.md#from-a-single-cell-de-table-to-pathway-evidence) · [Kang PBMC](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583) · [Crowell dataset](https://doi.org/10.6084/m9.figshare.8976473.v1)

## Benchmark sources

- The mixed-ID challenge used [HGNC](https://www.genenames.org/) and [Mouse Genome Informatics](https://www.informatics.jax.org/) labels. The feature-level check used [10x human PBMC 1k v3](https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3/pbmc_1k_v3_filtered_feature_bc_matrix.tar.gz), [10x mouse Neuron 1k v3](https://cf.10xgenomics.com/samples/cell-exp/3.0.0/neuron_1k_v3/neuron_1k_v3_filtered_feature_bc_matrix.tar.gz) and an Ensembl 116 cross-reference. Local tool documentation is available for [AnnotationDbi](https://bioconductor.org/packages/AnnotationDbi/) and [clusterProfiler](https://bioconductor.org/packages/clusterProfiler/).
- Resnik input terms came from [10x PBMC3k](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz) and [GSE288486](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE288486). Read the method references for [GOSemSim](https://bioconductor.org/packages/GOSemSim/) and [rrvgo](https://bioconductor.org/packages/rrvgo/). The ten-term comparison used [MSigDB mouse signatures](https://www.gsea-msigdb.org/gsea/msigdb/mouse/collections.jsp) and [GO.db](https://bioconductor.org/packages/GO.db/).
- Ranked enrichment used [fgsea](https://bioconductor.org/packages/fgsea/) and frozen [Reactome](https://reactome.org/) collections. These references describe the underlying data and tools. The numerical comparisons on this page are Genekitr project evaluations.
- The [enrichment optimization preview](#enrichment-optimization-preview) re-used the frozen OPC and GluN2 inputs from [GSE162170](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE162170) and Reactome 2026.2.Hs. It used the same [software versions (CSV)](../site/examples/benchmarks/enrichment-versions.csv), including BiocParallel 1.47.0 for the worker tests.
- The [repeated ORA comparison](#repeated-ora) used 12 overlapping, constructed foregrounds per dataset and compared both prebuilt Genekitr and clusterProfiler references. The timing summaries include setup costs and model-specific query times.
- [Single-call ORA across studies](#single-call-ora-across-studies) used RNA sequencing from [Trevino](https://doi.org/10.1016/j.cell.2021.07.039), [Kang](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE96583), [HIRIS-Atlas](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE306664) and [Crowell](https://doi.org/10.1038/s41467-020-19894-4). The two microarray inputs came from [GSE27262](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE27262) and [GSE66272](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE66272).
- The [release comparison](#compare-ora-and-gsea-tools) and the [candidate follow-up](#updated-enrichment-performance) reuse frozen inputs from those studies. Comparator documentation includes [clusterProfiler](https://bioconductor.org/packages/release/bioc/html/clusterProfiler.html), [fgsea](https://bioconductor.org/packages/release/bioc/html/fgsea.html), [GSEApy](https://gseapy.readthedocs.io/en/latest/run.html), [hypeR](https://bioconductor.org/packages/release/bioc/vignettes/hypeR/inst/doc/hypeR.html), [WebGestaltR](https://cran.r-project.org/package=WebGestaltR), [Broad GSEA](https://docs.gsea-msigdb.org/GSEA/GSEA_User_Guide/).
