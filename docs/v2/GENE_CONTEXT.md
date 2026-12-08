# Gene context in public datasets

Use human or mouse genes with the atlas and filters you would pass to
`genExpr()`. Each source includes its data, unit and lookup status.

```r
cancer <- genContext("TP53", atlas = c("gtex", "tcga"),
                      study = "brca_tcga_pan_can_atlas_2018",
                      literature = "breast cancer")
cancer$atlas$gtex$data
cancer$atlas$tcga$summary
cancer$literature$summary

immune <- genContext("FOXP3", atlas = "immune")
immune$atlas$immune$summary
immune$atlas$immune$data

brain <- genContext("TCF7L2", atlas = "dev", tissue = "occipital neocortex")
brain$atlas$dev$data[c("group", "stage", "expression", "donors")]

melanoma <- genContext("CD274", atlas = "tcga", study = "SKCM")
melanoma$atlas$tcga$data
```

| Source | Evidence | Scope |
|---|---|---|
| [GTEx Portal](https://gtexportal.org/home/) | Tissue median TPM and tissue ontology ID | GTEx v8, GENCODE v26 |
| [cBioPortal](https://www.cbioportal.org/) | Sample and patient identifiers, batch-normalized RNASeqV2 RSEM values and a cohort median | Selected TCGA PanCancer Atlas study and expression profile |
| [Human Protein Atlas](https://www.proteinatlas.org/humanproteome/immune+cell) | Blood-cell specificity, detection distribution and nTPM for reported enriched cell types | Human Blood Atlas |
| [UCSC Xena](https://xenabrowser.net/) | Group expression summaries for the selected cancer code | TCGA Pan-Cancer Atlas or Toil |
| [BrainSpan](https://www.brainspan.org/) | Regional expression and developmental age | Human developmental brain |
| [Allen Brain Atlas](https://developingmouse.brain-map.org/) | Regional in situ hybridization expression energy | Mouse developmental brain |

The source tables retain their own measurement units and specimen definitions.
Use a matched design and compatible expression processing for tumor versus
normal comparisons. A Blood Atlas classification can be available when the
source has no cell-specific values to report. Each requested atlas returns
its source, dataset, retrieval time and lookup status.

To keep your differential expression and pathway evidence in the same
result, supply a human `cellEnrich()` result as `fit` and use its exact
canonical ID. Use symbols or Ensembl IDs to link GTEx and the Blood Atlas.

## Check cross-assay coverage for a gene

Check where CD274 has RNA, DNA methylation and copy-number values before
comparing samples by JAK1 variant status. The CPTAC query adds a separate
lung cancer RNA–protein analysis.

~~~r
variants <- genMut("JAK1", study = "SKCM", expr = "CD274",
                   meth = "cg02823866", cna = "CD274", classify = TRUE)
protein <- genProt("CD274", study = "LUAD")
x <- genContext("CD274", variants = variants, protein = protein)
x$evidence

genMutEffect(x$variants, "CD274")
genCor(data = x$protein, x = "rna", y = "protein")
~~~

`n` counts samples with all assays named in a row. `total` counts input
samples of that type. In mutation rows, a sample must have a reported
variant or a study record showing it was profiled. The CPTAC and TCGA
analyses use their own cohorts. If a methylation probe ID appears in the
summary, use its annotation to check the locus and interpret the beta value.

## Review and export a candidate list

~~~r
protein <- genProt(c("CD274", "B2M"), study = "LUSC")
x <- genContext(c("cd274", "29126", "B2M"), protein = protein)
x$mapping
x$evidence
exportXlsx(x, filename = "candidates.xlsx")
~~~

The spreadsheet includes the mapping decisions, evidence, available detail
tables and source information. The single-gene result still exposes its
detail tables directly. With multiple inputs, use x$genes for gene details.
An ambiguous identifier appears in the mapping table with its candidates.

Use listBiosamples("liver", id = "FADS1") to find expression, eQTL and
protein catalogs. The call column gives an example for each match.

## Review a candidate target in the developing brain

~~~r
region <- genRegion("chr10:112945000-113031000", flank = 0, cell = "OPC")
links <- genLink(region)
x <- genContext("TCF7L2", links = links, atlas = "dev",
                tissue = "occipital neocortex")
x$evidence
x$regulatory$candidates
x$regulatory$gencode
x$regulatory$shared
x$regulatory$models
exportXlsx(x, filename = "TCF7L2-evidence.xlsx")
~~~

The contact row describes genomic coordinates in fetal OPCs. The RNA row
describes an independent brain tissue atlas. Read the two annotation
tables to see whether the contact can support more than one candidate.
The shared contact sheet gives the other gene and both contact intervals.
The model sheet records the original annotation labels and matching rule.
BrainSpan occipital neocortex contributes two ages with one donor each.
Use the donor counts to assess the coverage of the selected regions.

## Literature by disease or model

```r
papers <- getPubmed("TP53", c("glioblastoma", "organoid"),
                    num = 20, evidence = TRUE, sort = "cited")
papers$TP53$summary
papers$TP53$papers
papers$TP53$query
```

Every context concept must match. Selected concepts such as mouse, brain,
and myelin expand to synonyms and MeSH terms. For example, the myelin
concept includes myelination, demyelination and remyelination. Spp1 queries
include osteopontin and secreted phosphoprotein 1. Use `aliases` to add
verified names for other genes. With `expand = FALSE`, the input phrases
are searched literally. The returned `query` includes the full search.
To count publications in a
defined subset, supply `publication_type` or `journal_issn`. A query can, for
example, return the total for a disease, the count indexed as clinical trials,
and individual PMID links. Citation counts show attention. Use the article
metadata and abstracts to check the model, design and findings. The summary
includes total hits independently of the number of rows retrieved. Failed
supplementary counts appear as missing values with an explanation in
`count_errors`.

## Annual trends and full Excel exports

```r
x <- getPubmed("TP53", list(
  Glioblastoma = "glioblastoma",
  Organoids = c("glioblastoma", "organoid")
), trend = TRUE, excel = "TP53-literature.xlsx")

x$TP53$plot
x$TP53$trend
x$TP53$excel
```

Each element of a named list defines a separate search field. Phrases in the
same element must all match. Fields may overlap. The same article can appear
under multiple fields in the workbook. Annual counts use all matching PubMed
records and include zero-count years between the first match and the current
year. A missing publication year is recorded in the trend table. The latest
year may still be incomplete.

Use `trend = TRUE` for annual counts with a preview of `num` articles.
NCBI PubMed E-utilities supplies the preview, annual counts, and full Excel
export. They use the same search and publication dates. An electronic date
is used when the publication date is missing. Citation ordering uses
PubMed Central citations reported by NCBI. Records without a citation
count are placed last. For searches above 9,999 matches, the export keeps
the server order for the first 9,999 records and includes the remaining
PMIDs from disjoint ranges. Interactive sessions update a single progress bar as batches arrive.
Set `progress = FALSE` for quiet execution. Supplying
`excel` retrieves all matching article records and returns the saved file
path. The workbook includes search counts, exact query strings, annual
counts when requested, and articles with PMID links, journals and available
abstracts. Very long abstracts are limited to Excel's 32,767-character cell
limit in the workbook. The returned R records retain the full text fields.
When both outputs are requested, yearly counts are derived from the same
records as the workbook. If retrieval stops midway, rerun with the same
search and Excel path to resume completed pages.

## Natural-language literature questions

Install and open the Ollama app on macOS or Windows. In the RStudio Console,
run `setModel()` to choose Qwen2.5 1.5B (about 1 GB) or Qwen3 8B
(about 5.2 GB). Genekitr downloads the selected model if needed and saves your
choice for future R sessions. [Ollama installers](https://ollama.com/download)

```r
setModel()
```

To select a model in a script, pass its Ollama name, for example
`setModel("qwen2.5:1.5b")`.

RStudio shows a progress bar as Ollama downloads the model, then reports
verification separately. Use `progress = FALSE` to hide the bar in scripts.
If the download fails, download Qwen's model in your browser and import it
into Ollama. [Manual download links for mainland China and other regions](https://github.com/reedliu/genekitr/blob/master/docs/QUICK_START.md#if-the-model-download-fails)

Your question and follow-up context are processed on your device without an
API key. Genekitr sends the resulting search query to NCBI PubMed.
The model can extract new English or Chinese topics from your question.
Inspect `query` and `interpretation$notes` for the resulting terms and any
conditions the model could not express.

```r
x <- getPubmed(
  question = "找小鼠脑中 Spp1 与髓鞘的原始研究",
  num = 10
)
x$Spp1$interpretation
x$Spp1$query
x$Spp1$papers[, c("year", "title", "url")]

y <- getPubmed(
  question = "只看再髓鞘化",
  previous = x$Spp1$interpretation,
  num = 10
)
y$Spp1$query
```

Only the constructed search terms are sent to NCBI PubMed. Inspect `query`
to see what was searched. The example links mouse, brain and myelin with
AND, then replaces the myelin topic with remyelination for the follow-up.
Asking for original research excludes records indexed as reviews or
meta-analyses. Confirm the design from the article records.

Supply multiple symbols with commas or conjunctions. Genekitr applies the
same topics to each gene and returns its papers and hit counts separately.

```r
batch <- getPubmed(
  question = "Spp1、Mbp 和 Plp1 在小鼠髓鞘中是否和疾病相关",
  num = 10
)
do.call(rbind, lapply(batch, function(gene) gene$summary))
batch$Mbp$papers

ms <- getPubmed(question = "只看多发性硬化", previous = batch$Spp1$interpretation,
                num = 10)
```

The general disease topic searches for disease mentions and relevant PubMed
index terms. A named disease narrows the search. Use the abstracts to check
the experimental model and the relationship studied.

Keyword searches work without model setup. Keywords combine with AND.

```r
getPubmed("Spp1", c("mouse", "brain", "myelin"), num = 10)
```
