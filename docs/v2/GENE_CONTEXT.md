# Gene context in public datasets

Use a human gene symbol or Ensembl gene ID. Choose the public sources that
match your question.

```r
cancer <- geneContext("TP53", atlas = c("gtex", "tcga"),
                      study = "brca_tcga_pan_can_atlas_2018",
                      literature = "breast cancer")
cancer$atlas$gtex$data
cancer$atlas$tcga$summary
cancer$literature$summary

immune <- geneContext("FOXP3", atlas = "immune")
immune$atlas$immune$summary
immune$atlas$immune$data
```

| Source | Evidence | Scope |
|---|---|---|
| [GTEx Portal](https://gtexportal.org/home/) | Tissue median TPM and tissue ontology ID | GTEx v8, GENCODE v26 |
| [cBioPortal](https://www.cbioportal.org/) | Sample and patient identifiers, batch-normalized RNASeqV2 RSEM values and a cohort median | Selected TCGA PanCancer Atlas study and expression profile |
| [Human Protein Atlas](https://www.proteinatlas.org/humanproteome/immune+cell) | Blood-cell specificity, detection distribution and nTPM for reported enriched cell types | Human Blood Atlas |

The source tables retain their own measurement units and specimen definitions.
Use a matched design and compatible expression processing for tumor versus
normal comparisons. A Blood Atlas classification can be available when the
source has no cell-specific values to report. Each requested atlas returns
its source, dataset, retrieval time and lookup status.

To keep your differential expression and pathway evidence in the same
result, supply a human `cellEnrichment()` result as `fit` and use its exact
canonical ID. Use symbols or Ensembl IDs to link GTEx and the Blood Atlas.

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

Example validation used GTEx v8, TCGA breast cancer and the Blood Atlas.
ICGC cancer cohorts and developmental references are subsequent additions.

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

Choose one way to interpret your question. Keyword searches work independently
of this setup.

| Provider | Setup | Default model |
| --- | --- | --- |
| Ollama | Run the model on your computer | `qwen2.5:1.5b` |
| OpenAI | Set `OPENAI_API_KEY` in your user `.Renviron` and restart R | `gpt-4o-mini` |
| DeepSeek | Set `DEEPSEEK_API_KEY` in your user `.Renviron` and restart R | `deepseek-flash` |

For a cloud model, choose one of these settings. The selected provider receives
the question and the previous search plan when you refine a search. Calls
count toward usage on your provider account. Open your user configuration with
`file.edit("~/.Renviron")`, add the matching API key variable there, and restart R.

```r
options(genekitr.pubmed_provider = "openai")
# Or choose DeepSeek
# options(genekitr.pubmed_provider = "deepseek")
```

For local use, choose `options(genekitr.pubmed_provider = "ollama")`.
Install Ollama, then open the app or run `ollama serve` in Terminal.
Open another Terminal window to download the default model.
[Install Ollama](https://ollama.com/download)

```sh
ollama pull qwen2.5:1.5b
```

Genekitr connects to the local service at `127.0.0.1:11434`. If you try
`question =` before setup is complete, the R console shows the next step.
Rerun your search after setup. To use PubMed while setting up the model, try
`getPubmed("Spp1", c("mouse", "brain", "myelin"), num = 10)`.

In R, ask a question about one explicitly named gene.

```r
x <- getPubmed(
  question = "找小鼠脑中 Spp1 与髓鞘的原始研究",
  trend = TRUE
)
x$Spp1$interpretation
x$Spp1$query
x$Spp1$papers[, c("year", "title", "url")]

y <- getPubmed(
  question = "只看再髓鞘化",
  previous = x$Spp1$interpretation,
  trend = TRUE
)
y$Spp1$query
```

The selected model interprets the question in a fixed search format. Genekitr runs the
resulting query in PubMed. The interpretation shows the gene, each search
concept, and any qualifications the model could not express. Check the
query and article metadata before drawing a conclusion. Asking for original
research excludes records indexed as reviews or meta-analyses. Confirm the
study design from the individual records. The trend and Excel options use
the same retrieval workflow for natural-language and keyword searches.
Set `options(genekitr.pubmed_model = "your-model")` to choose a different
model supported by the selected provider. Set the option to `NULL` to
restore that provider's default.
