## Reconcile identifiers before joining tables {#gene-ids-workflow}

A differential expression table, an atlas and a pathway database can refer to the same gene with different identifiers. Mapping before the join preserves the original IDs and makes ambiguous matches visible.

```r
mapped <- transId(c("TP53", "672", "ENSG00000146648"),
                  c("symbol", "entrez"), org = "human", keepNA = TRUE)
mapped[c("input_id", "symbol", "entrezid")]
```

| Input | Symbol | Entrez |
| --- | --- | --- |
| TP53 | TP53 | 7157 |
| 672 | BRCA1 | 672 |
| ENSG00000146648 | EGFR | 1956 |

One input can produce multiple rows. Review repeated `input_id` values before merging them into a one-row-per-gene table. An empty target with `keepNA = TRUE` identifies an input that needs review. Use `genInfo()` to check the matched gene or its assembly, then give the matched IDs to a collection in the same namespace. [Run enrichment](enrichment.html#genora)

## Compare tumor and normal RNA in one atlas {#expression-workflow}

A gene can look abundant in a public atlas while the relevant comparison depends on the tissue and control group. `genExpr()` exposes the groups and their coverage. `plotExpr()` displays their distributions.

```r
rna <- genExpr("TFAP2A", atlas = "toil", study = "LUAD", output = "full")
rna
plotExpr("TFAP2A", atlas = "toil", study = "LUAD",
         group = c("tumor", "tcga_normal", "gtex_normal"))
```

<details class="guide-example">
<summary>Show the full Toil summary</summary>
<pre><code>gene group cohort         sample_type expression    q25     q75   n donors
1 TFAP2A  LUAD   TCGA       Primary Tumor      2.173  1.008  3.2450 513    513
2 TFAP2A  LUAD   TCGA     Recurrent Tumor      2.174  1.835  2.5130   2      2
3 TFAP2A  LUAD   TCGA Solid Tissue Normal     -1.283 -2.114 -0.5125  59     59
4 TFAP2A  Lung   GTEx       Normal Tissue     -1.392 -2.178 -0.4131 288    266</code></pre>
</details>

The plot compares these three groups from the full table on the Toil scale, `log2(TPM + 0.001)`.

| Group in the plot | Samples | TFAP2A median |
| --- | ---: | ---: |
| TCGA primary tumor | 513 | 2.17 |
| TCGA adjacent normal | 59 | −1.28 |
| GTEx normal lung | 288 | −1.39 |

The full table also reports two recurrent tumors in a separate row. Compare the medians and interquartile ranges to see the difference in expression and the overlap between groups. Check the sample and donor counts before deciding which comparison to follow. For a question about two genes in the same tumors, continue with sample-matched measurements. [Correlation workflow](correlation.html#gencor)

## Check whether RNA and protein track together {#protein-workflow}

RNA and protein summaries can come from different people and different assays. To check concordance in a tumor cohort, pair the two measurements by sample and count how many pairs are available.

```r
d <- genProt(c("CD274", "B2M", "JAK1", "EGFR"), study = "LUAD")
with(d, table(gene, paired = is.finite(rna) & is.finite(protein)))
plotProt(d)
```

In the CPTAC figure below, CD274 has 96 complete pairs out of 110 samples. The other three genes each have 110 pairs. Compare the paired counts and the scatter within each panel. The panel scales are gene-specific. For CD274, pass the paired RNA and protein columns to `genCor()` to report an estimate and its interval. Use the normal-tissue examples when your question is where a protein is expressed. [CPTAC LUAD](https://www.cbioportal.org/study/summary?id=luad_cptac_2020) · [Correlation workflow](correlation.html#gencor)

## Follow an expression-associated allele to a published trait {#variants-workflow}

A gene-level eQTL result and a GWAS trait can be connected through a variant. `genQtl()` provides tissue-level expression associations, and `genGwas()` retrieves studies that report the same rsID.

```r
qtl <- genQtl("FADS1", c("Liver", "Whole Blood"), rsid = "rs174546",
              output = "full")
gwas <- genGwas(unique(qtl$rsid), n = 5, output = "full")
qtl[c("gene", "tissue", "rsid", "effect_allele", "nes", "p")]
gwas[c("rsid", "allele", "trait", "p", "study")]
```

<details class="guide-example">
<summary>Show GTEx tissue effects</summary>
<pre><code>   gene      tissue     rsid effect_allele       nes           p
1 FADS1       Liver rs174546             T -0.383586 4.58033e-06
2 FADS1 Whole Blood rs174546             T  0.191449 1.56610e-06</code></pre>
</details>

<details class="guide-example">
<summary>Show GWAS associations</summary>
<pre><code>      rsid allele                                                   trait       p        study
1 rs174546      T       Ratio of omega-3 fatty acids to total fatty acids 7e-1217 GCST90301960
2 rs174546      T Ratio of 22:6 docosahexaenoic acid to total fatty acids  3e-674 GCST90301956
3 rs174546      T        Lysophosphatidylethanolamine_22:4_[M-H]1- levels  5e-284 GCST90060164
4 rs174546      T             Lysophosphatidylcholine_20:4_[M+H]1+ levels  3e-261 GCST90060167
5 rs174546      T              Phosphatidylcholines (18:0/20:4) (Model 1)  1e-256 GCST90830201</code></pre>
</details>

Read the effect allele and tissue in the eQTL table. In the GWAS, rs174546-T is associated with a lower ratio of omega-3 to total fatty acids in study GCST90301960. Use `annotateSnp()` for assembly and allele checks. To test whether the tissue expression and trait share an underlying signal, take regional summary statistics and linkage disequilibrium into a colocalization analysis. [GWAS study](https://www.ebi.ac.uk/gwas/studies/GCST90301960)

## Check which evidence is available for your candidate {#gene-evidence-workflow}

A candidate can have RNA, protein and methylation evidence from several cohorts. For a matched analysis, the number of samples shared by the assays determines what can be tested. `genContext()` keeps the sources and coverage with the gene.

```r
variants <- genMut("JAK1", study = "SKCM", expr = "CD274", meth = "cg02823866")
x <- genContext("CD274", variants = variants)
x
x$evidence
exportXlsx(x, filename = "cd274-evidence.xlsx")
```

Read the complete-case count `n` and total `total` per study and sample type. The evidence table also gives links to the source records. Check `x$problems` if one of the requested sources is unavailable. Use the matched sample table for methylation–RNA analysis and the exported workbook to track which source and probe you used. [Sample-matching example](#check-cross-assay-coverage) · [Tumor profiles](tumor-profiles.html#genmut)

## Turn a gene name into a literature search you can audit {#literature-workflow}

A gene search is easier to review when the exact query, articles and yearly counts are available together. Start with a specific gene and disease, then check whether the search captured the studies you need.

```r
x <- getPubmed("TP53", "glioblastoma", num = 10, trend = TRUE)
x$TP53$query
head(x$TP53$papers[c("pmid", "journal", "year")], 4)
x$TP53$plot
```

<details class="guide-example">
<summary>Show the first four PubMed records</summary>
<pre><code>      pmid                        journal year
1 18772890                         Nature 2008
2 36544023                         Nature 2023
3 38821638 Clinics in laboratory medicine 2024
4 30343896                           Cell 2018</code></pre>
</details>

The query shows what PubMed received. In this example both `TP53` and `glioblastoma` must appear in the title or abstract. The paper table includes the PMID, year and abstract for screening. The plot counts indexed publications by year. `num` limits the table you see. To review all matches, rerun with `excel = "tp53-glioblastoma.xlsx"`. Use PMIDs to read the study design and match the model or disease to your question. Set up the local model if you want to start with a natural-language query or request an explanation in Chinese. [Local model setup](#setmodel)

## Decide whether to test a selected list or a full ranking {#enrichment-workflow}

Start with what your differential analysis produced. ORA asks whether a selected list contains more pathway members than expected in the eligible background. GSEA asks where a pathway's genes fall in the full signed ranking.

| Input | Method | What to read first |
| --- | --- | --- |
| Selected genes and eligible background | [genORA()](#genora) | `Count` and `geneID` identify overlapping genes. Read `p.adjust` alongside the background and effect measure. |
| All tested genes with signed scores | [genGSEA()](#gengsea) | Read `NES` for direction, `p.adjust` for adjusted evidence and `core_enriched_geneID` for the leading edge. |

In the bundled human example below, KEGG Cell cycle has 23 selected genes in ORA and a GSEA NES of about −2.80. The first result reflects overlap with a list selected by absolute fold change. The second locates the pathway toward the negative end of the ranking. Use the leading edge to inspect individual genes or save the full GSEA object to preserve the statistics for plotting. [Save and redraw](#save-gsea)

## Reuse the statistics from an existing enrichment report {#import-and-plot-workflow}

You may already have a tool's pathway table and want a figure or a workbook that fits the rest of your analysis. Choose the importer for its format and keep the original background and statistical columns with the result.

| Input | Import | Next step |
| --- | --- | --- |
| clusterProfiler R object | [importCP()](#importcp) | Draw the ORA table with `plotEnrich()` or the GSEA list with `plotGSEA()`. |
| PANTHER report | [importPanther()](#importpanther) | Use `stats_metric = "qvalue"` for the reported FDR. |
| ShinyGO export | [importShinyGO()](#importshinygo) | Check the selected genes and pathway counts before plotting. |
| Other enrichment table | [asEnrich()](#asenrich) | Verify the standardized column names and units from the original analysis. |

In the dot plot below, compare the fold enrichment along the x-axis with the number of genes and adjusted P value encoded by each dot. Keep the table alongside the PDF so a collaborator can see which terms were selected and check the reported values. [Excel export](gene-evidence.html#exportxlsx)

## Compare treatments at the donor level {#single-cell-workflow}

Thousands of cells from one person do not represent thousands of biological replicates. For differential expression by cell type, Genekitr groups raw counts by sample and cell type, fits the donor-level comparison, and keeps the eligibility decisions.

```r
# sc contains raw counts and sample, donor, cell type and condition metadata.
bulk <- cellBulk(sc)
bulk$replicates
de <- cellDE(sc, contrast = c("control", "treated"))
attr(de, "coverage")
fit <- cellEnrich(de, sets, method = "GSEA", scope = "all_tested")
head(fit$drivers)
```

Review the donor and sample counts before interpreting a `log2fc` or `p_adjust` value. Positive `log2fc` in this contrast means higher expression in the treated condition. Supply your pathway collection as `sets` and keep all tested genes in the GSEA ranking. Its `drivers` table links a pathway back to the differential-expression rows. Try the paired example for a full workflow. [Paired example](https://github.com/reedliu/genekitr/blob/feat/gene-context-evidence/docs/v2/cell-enrichment-pbmc.R)

## Ask whether two measurements vary together in the same tumors {#correlation-workflow}

Group summaries can hide the sample-level relationship. `genCor()` uses complete pairs in a defined cohort. `plotCor()` shows both the pattern and the number of paired samples.

```r
fit <- genCor(c("CD274", "STAT1"), study = "LUAD")
fit$summary
head(fit$data)
plotCor(fit)
```

The figure below uses 510 primary tumors. Read the rank correlation alongside the scatter and the paired denominator. For a cross-assay question, first match sample IDs and inspect missingness. The melanoma example shows how comparing adjusted and unadjusted correlations on the same samples helps assess sensitivity to tumor purity. Use the stored sample table to repeat the analysis in an independent cohort. [Purity example](#plotcor)

## Explore a survival association with explicit follow-up {#survival-workflow}

To explore whether a gene's expression tracks survival, connect expression and follow-up by patient. `genSurv()` records how patients enter the analysis. `plotSurv()` shows the comparison over time.

```r
s <- genSurv("MKI67", study = "LUAD")
s$summary
s$cox
plotSurv(s)
```

The example uses 501 patients and splits expression at the observed median. Read patient and event counts with the curves. Follow the numbers at risk to see where few patients support the estimates. The Cox table gives the hazard ratio per one standard deviation of continuous expression. Take a prespecified threshold or a continuous model into a separate cohort and account for clinical covariates when testing a prognostic claim. [TCGA LUAD](https://www.cbioportal.org/study/summary?id=luad_tcga_pan_can_atlas_2018)

## Match mutation status and expression before testing a contrast {#tumor-profiles-workflow}

The subjects profiled for a mutation may differ from those with usable RNA. `genMut()` joins assays by sample and records the profiling status. This gives you the denominator for testing an expression difference.

```r
d <- genMut("JAK1", study = "SKCM", expr = "CD274", classify = TRUE)
with(d, table(status, has_rna = is.finite(expression_CD274)))
plotMut(d)
set.seed(247)
genMutEffect(d, "CD274")
```

Separate profiled samples with a reported mutation, profiled samples without a report and samples outside the profile. The contrast compares expression by variant class within sample type. In metastatic melanoma, 15 missense-only patients have a median CD274 difference of −0.95 on the log2(RSEM + 1) scale, with a 95% interval from −1.78 to 0.36. Read counts and intervals with each estimate. The figure below shows how a leave-one-out range makes a rare class easier to assess. Use `genCor()` if the follow-up question concerns two continuous assays such as methylation and RNA. [TCGA SKCM](https://www.cbioportal.org/study/summary?id=skcm_tcga_pan_can_atlas_2018) · [Matched correlation](correlation.html#gencor)

## Carry more than one candidate forward when promoters share a contact {#regulatory-regions-workflow}

The nearest gene can differ from the gene prioritized by a contact track. `genRegion()` collects the observed tracks and `genLink()` compares positional and contact evidence for candidate genes.

```r
locus <- genRegion("chr10:112945000-113031000", flank = 0, cell = "OPC")
links <- genLink(locus)
subset(as.data.frame(links), element == "EH38E2925636",
       select = c(gene, contact, priority, priority_gencode, tss_sensitive))
plotLink(links, element = "EH38E2925636", annotation = "gencode")
```

<details class="guide-example">
<summary>Show candidate genes and priorities</summary>
<pre><code>gene   contact priority priority_gencode tss_sensitive
267       TCF7L2  Recorded        1                1          TRUE
268 LOC124902502 No record        2                1          TRUE</code></pre>
</details>

For this fetal OPC element, RefSeq places TCF7L2 first through contact evidence. With GENCODE, a nearby lncRNA has a TSS in the same 2 kb contact bin and shares first priority. Check the bin coordinates and annotation version in the result. Carry both transcripts into an element perturbation follow-up and preserve the region and gene models for reproducibility. [Fetal neocortex study](https://doi.org/10.1038/s41586-026-10987-6)
