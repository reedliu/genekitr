args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || !dir.exists(args[1L])) {
  stop("From the repository root, run Rscript docs/site/prepare.R <empty-directory>.")
}

stage <- normalizePath(args[1L])
if (length(list.files(stage, all.files = TRUE, no.. = TRUE))) {
  stop("Choose an empty staging directory.")
}
stopifnot(read.dcf("DESCRIPTION", fields = "Package")[1L, 1L] == "genekitr")

templates <- c("_quarto.yml", "index.qmd", "regulation.qmd", "guide.css")
stopifnot(all(file.copy(file.path("docs/site", templates), stage)))
assets <- file.path(stage, "assets")
dir.create(assets)
example_dir <- "docs/site/examples"
example_files <- file.path(example_dir, c("home-basic.svg", "home-pro.svg",
                                          "home-basic.csv", "home-pro.csv",
                                          "basic-ora.png", "basic-ora.pdf",
                                          "pro-comparison.png", "pro-comparison.pdf", "ddi2-history.svg"))
plots <- list.files("docs/v2", pattern = "\\.png$", full.names = TRUE)
stopifnot(all(file.copy(c("docs/genekitr-hex.png", plots, example_files), assets)))
guide_assets <- file.path(assets, "guides")
dir.create(guide_assets)
guide_files <- list.files(file.path(example_dir, "guides"),
                          pattern = "\\.(svg|pdf|csv)$", full.names = TRUE)
guide_files <- c(guide_files, file.path(example_dir, "guides",
                                      c("pathway-context-example.rds", "enrichment-sensitivity.R",
                                        "de-table-enrichment.R", "de-example-sets.tsv")))
stopifnot(length(guide_files) > 0L, all(file.copy(guide_files, guide_assets)))
benchmark_assets <- file.path(assets, "benchmarks")
dir.create(benchmark_assets)
benchmark_files <- list.files(file.path(example_dir, "benchmarks"),
                              pattern = "\\.(svg|pdf|csv)$", full.names = TRUE)
stopifnot(length(benchmark_files) > 0L, all(file.copy(benchmark_files, benchmark_assets)))

example_text <- function(name) {
  readLines(file.path(example_dir, name), warn = FALSE, encoding = "UTF-8")
}

code_block <- function(lines) {
  c("```r", lines, "```")
}

example_figure <- function(file, caption, alt) {
  c("::: {.example-figure}",
    sprintf('![%s](assets/%s){fig-alt="%s"}', caption, file, alt),
    ":::")
}

guide_figure <- function(stem, caption, alt) {
  file <- paste0("guides/", stem)
  c(example_figure(paste0(file, ".svg"), caption, alt),
    "", sprintf("[PDF](assets/%s.pdf) · [Plot data (CSV)](assets/%s.csv)", file, file))
}

viewgo_output <- function(stem, title, explanation) {
  c("::: {.result-panel}", "", paste0("**", title, "**"), "",
    example_text(paste0("guides/", stem, ".md")), "", ":::",
    "", explanation, "",
    '<details class="result-details">', "<summary>See the R printout</summary>", "",
    "```text", example_text(paste0("guides/", stem, ".txt")), "```", "", "</details>")
}

guides <- c(
  "README.md" = "workflows.qmd",
  "BENCHMARKS.md" = "benchmarks.qmd",
  "GENE_IDS.md" = "gene-ids.qmd",
  "ENRICHMENT.md" = "enrichment.qmd",
  "INPUT_DIAGNOSTICS.md" = "input-diagnostics.qmd",
  "PATHWAY_SCORES.md" = "pathway-scores.qmd",
  "GENE_CONTEXT.md" = "gene-evidence.qmd",
  "PRIORITY.md" = "candidate-priority.qmd",
  "STRUCTURE.md" = "variants.qmd",
  "PANELS.md" = "linked-figures.qmd",
  "COMPOSITE.md" = "pathway-figures.qmd"
)
github <- "https://github.com/reedliu/genekitr"
replacements <- c(
  "../../README.md" = "quick-start.qmd",
  "../../NEWS.md" = paste0(github, "/releases/tag/v2.0.0"),
  "NEWS.md" = paste0(github, "/releases/tag/v2.0.0"),
  "../genbind.Rmd" = "regulation.qmd#genbind",
  "../genreg.Rmd" = "regulation.qmd#evidence",
  "../site/examples/benchmarks/" = "assets/benchmarks/",
  "../site/examples/guides/" = "assets/guides/",
  "cell-enrichment-pbmc.R" = paste0(github, "/blob/v2/docs/v2/cell-enrichment-pbmc.R"),
  "docs/v2/ENRICHMENT.md" = "enrichment.qmd",
  guides,
  setNames(file.path("assets", basename(plots)), basename(plots))
)

metadata <- function(title) {
  c("---", paste0("title: ", encodeString(title, quote = '"')), "---", "")
}

rewrite_links <- function(lines) {
  for (from in names(replacements)) {
    lines <- gsub(paste0("](", from), paste0("](", replacements[[from]]), lines, fixed = TRUE)
  }
  lines
}

related_functions <- function(aliases) {
  c("", "## Related functions", "",
    sprintf('- <span id="%s"></span> [%s](reference.qmd#%s)', tolower(aliases), sprintf("`%s()`", aliases),
            tolower(aliases)))
}

insert_result <- function(lines, marker, result) {
  i <- which(lines == marker)
  stopifnot(length(i) == 1L)
  append(lines[-i], result, after = i - 1L)
}

regulation <- file.path(stage, "regulation.qmd")
writeLines(insert_result(readLines(regulation, encoding = "UTF-8"), "<!-- binding-figure -->",
  guide_figure("chip-atlas-tp53",
    "TP53 peaks near the CDKN1A transcription start site in HCT 116, using the default 1 kb window on hg38. ChIP-Atlas returned peaks in 39 of 48 experiments and 14 of 15 BioProjects on 21 December 2026. Several experiments can belong to the same project.",
    "ChIP-Atlas peak coverage in HCT 116. Peaks were reported in 39 of 48 experiments and 14 of 15 BioProjects.")),
  regulation, useBytes = TRUE)

for (name in names(guides)) {
  source <- readLines(file.path("docs/v2", name), warn = FALSE)
  stopifnot(startsWith(source[1L], "# "))
  title <- if (name == "README.md") "Workflows and data sources" else substring(source[1L], 3L)
  body <- rewrite_links(source[-1L])
  if (name == "README.md") {
    body[body == "### Compare two groups offline"] <- "## Compare two groups offline"
    export <- grep("^exportEnrich\\(fit", body)
    stopifnot(length(export) == 1L, body[export + 1L] == "```")
    body <- append(body, c(
      "", "### Read the result", "",
      example_text("pro-results.md"), "",
      "Both groups share the same background. T1 overlaps two genes in Group A and one in Group B. The example has no terms below an adjusted P of 0.05.",
      "",
      '::: {.callout-note collapse="true"}',
      "## Recreate the bar chart", "",
      code_block(example_text("plot-comparison.R")), ":::", "",
      example_figure(
        "pro-comparison.png",
        "The bars show gene overlap for each group and pathway. The analysis saved by exportEnrich() contains the results, inputs and replay script.",
        "Group A and B overlap T1 by two and one genes, and T2 by zero and one genes, respectively."
      ),
      "", "[Download the vector figure (PDF)](assets/pro-comparison.pdf)", ""
    ), after = export + 1L)
  }
  if (name == "GENE_IDS.md") {
    body <- c('<span id="geninfo"></span>', "", body)
    body <- insert_result(body, "<!-- lookup-result -->", c(
      "::: {.result-panel}", "",
      "**What you get**", "",
      "| Input symbol | Entrez Gene ID |",
      "| --- | --- |",
      "| `TP53` | `7157` |", "",
      ":::"
    ))
    body <- insert_result(body, "<!-- history-result -->", c(
      "::: {.result-panel}", "", "**Lookup output**", "",
      "| Input | Returned symbol |",
      "| --- | --- |",
      "| `6248` | `DDI2` |",
      "| `RSC1A1` | `DDI2` |", "",
      "**History record**", "",
      "| Previous Gene ID | Current Gene ID | Last change |",
      "| --- | --- | --- |",
      "| `6248` | `84301` | 2026-10-22 |", "", ":::",
      "", example_figure(
        "ddi2-history.svg",
        "Both inputs resolve to DDI2. The date applies to the retired ID replacement.",
        "Retired Gene ID 6248, replaced on 2026-10-22, and the alias RSC1A1 both resolve to DDI2 with current Gene ID 84301."
      ),
      "", "Verified with the human annotation release dated 2026-12-02 (`f43b8892cc3a-770abdff4ced`). [NCBI Gene record](https://www.ncbi.nlm.nih.gov/gene/84301)"
    ))
    body <- insert_result(body, "<!-- audit-result -->", c(
      "### Mapping summary", "",
      example_text("id-summary.md"), "",
      "Counts refer to input rows. The repeated `GENEA` input is included twice.", "",
      "::: {.result-panel}", "", "**Returned IDs**", "",
      example_text("id-results.md"), "", ":::", "",
      "`GENEA` resolves by an exact symbol match and `OLD_A` resolves by an alias. `SHARED` matches both `gene-A` and `gene-B`, so it has no selected ID. `UNKNOWN` has no reference match.",
      "",
      '<details class="result-details">',
      "<summary>See all seven candidate rows</summary>", "",
      "::: {.result-panel}", "", example_text("id-candidates.md"), "", ":::",
      "", "</details>"
    ))
  }
  if (name == "BENCHMARKS.md") {
    body <- insert_result(body, "<!-- benchmark-ora-startup -->", c(
      example_figure("benchmarks/ora-startup.svg",
        "The top panel includes package loading. The bottom panel starts after both packages have loaded. Both compare Genekitr 2.0.0 and clusterProfiler 4.22.1 on the same four Reactome workloads.",
        "Genekitr reaches the first ORA result sooner across all four studies when package loading is included. After loading, clusterProfiler has the shortest first function call in all four."),
      "", "[Download the figure (PDF)](assets/benchmarks/ora-startup.pdf) · [Plot data (CSV)](assets/benchmarks/ora-startup.csv)"
    ))
    body <- insert_result(body, "<!-- benchmark-id-challenge -->", c(
      example_figure("benchmarks/id-challenge.svg",
        "Unique Entrez matches on the 400-record challenge for each species. The table below includes additional lookup configurations.",
        "Genekitr found 395 human and 398 mouse reference IDs. OrgDb with alias fallback found 344 and 313. Direct OrgDb queries found 180 and 178."),
      "", "[Download the figure (PDF)](assets/benchmarks/id-challenge.pdf) · [Selected chart counts (CSV)](assets/benchmarks/id-challenge.csv)"
    ))
    body <- insert_result(body, "<!-- benchmark-go-display-budget -->", c(
      example_figure("benchmarks/go-benchmark.svg",
        "Each method displays ten GO terms in 34 mouse signatures. The left panel shows held-out recall. The right panel shows the number of distinct annotated genes across the ten terms. Dots show means, intervals are 95% bootstrap intervals across signatures, and dashed lines mark the Genekitr default.",
        "Genekitr recovered 29.22% of held-out genes with 1,510 members on average. WebGestaltR weighted set cover recovered 34.73% with 2,011 members. Adjusted P ranking recovered 25.54% with 1,143 members."),
      "", "[Figure PDF](assets/benchmarks/go-benchmark.pdf) · [Plot data (CSV)](assets/benchmarks/go-benchmark.csv) · [Paired recall differences (CSV)](assets/benchmarks/go-benchmark-pairs.csv)"
    ))
  }
  if (name == "ENRICHMENT.md") {
    body <- insert_result(body, "<!-- viewgo-overview -->",
      viewgo_output("viewgo-overview", "Group overview from viewGO()",
        "The two original terms form one similarity group. The adjusted P value belongs to the representative. `Separate` counts members that have no pure is-a path to or from that representative."))
    body <- insert_result(body, "<!-- viewgo-id-result -->",
      viewgo_output("viewgo-id", "Result for GO:0034341",
        "The grouped Type II term can still be queried by its original ID. It retains its own adjusted P value and hits. D is present in this term's hits and absent from the representative's hits."))
    body <- insert_result(body, "<!-- viewgo-name-results -->",
      viewgo_output("viewgo-search", "Matches for “interferon”",
        "The search returns both original terms, each with its own adjusted P value and relationship to the representative."))
    body <- insert_result(body, "<!-- go-grouping-figure -->",
      guide_figure("go-grouping",
        "Adjusted P values for the two original terms. The filled marker identifies the default representative.",
        "Type I interferon response is the representative at adjusted P 0.001. The grouped Type II response has adjusted P 0.003 and extra hit D."))
    body <- insert_result(body, "<!-- viewgo-protected -->", c(
      "::: {.result-panel}", "", "**Mapping with protect = TRUE**", "",
      example_text("guides/viewgo-protected.md"), "", ":::",
      "", "`keep_direction` keeps the Type II term as its own representative because the proposed merge does not follow the required is-a direction."
    ))
    body <- c(body, related_functions(c("pathwayGenes", "pathwayReg")))
  }
  if (name == "INPUT_DIAGNOSTICS.md") {
    body <- insert_result(body, "<!-- ora-coverage-figure -->",
      guide_figure("ora-coverage",
        "Four of the five supplied background genes have an annotation in this collection. Each displayed term has two members in that effective background and one selected hit.",
        "The diagnostic counts two tested members and one input hit for T1 and for T2."))
  }
  if (name == "PATHWAY_SCORES.md") {
    body <- insert_result(body, "<!-- score-coverage -->", c(
      "::: {.result-panel}", "", "**Which pathways were scored?**", "",
      example_text("guides/score-coverage.md"), "", ":::",
      "", "Low coverage has one measured member and falls below `min_size = 4`. It is omitted from the score matrix. Cell cycle is scored with six measured members."
    ))
    body <- insert_result(body, "<!-- sample-scores -->",
      guide_figure("sample-scores",
        "One column per sample. C is control and T is treated. The cells show GSVA scores on their original scale. Each pathway label includes measured and total members.",
        "GSVA score heatmap for three pathways across five controls and five treated samples. Immune response scores rise and lipid metabolism scores fall in treated samples."))
    body <- insert_result(body, "<!-- paired-scores -->",
      guide_figure("paired-scores",
        "Each column shows treated minus control for one donor. D1 has differences of +1.47 for immune response and −1.78 for lipid metabolism. Cell cycle varies in direction across donors.",
        "A signed difference heatmap for five matched donors. Immune response rises in all five, lipid metabolism falls in all five, and cell cycle varies."))
  }
  if (name == "GENE_CONTEXT.md") {
    body <- insert_result(body, "<!-- gtex-figure -->",
      guide_figure("tp53-gtex",
        "Six highest medians for TP53 in GTEx v8 as retrieved on 21 December 2026. The unit is transcripts per million (TPM). EBV-transformed lymphocytes and cultured fibroblasts are cell culture categories. [GTEx Portal](https://gtexportal.org/home/gene/TP53)",
        "Six highest reported GTEx v8 medians for TP53. The leading category is EBV-transformed lymphocytes at 72.9 TPM."))
    body <- insert_result(body, "<!-- cptac-pairs-figure -->",
      guide_figure("cptac-cd274",
        "Each point is one primary tumor sample with both assays measured. The 21 December 2026 query returned 110 samples. The 96 complete pairs gave a Spearman correlation of 0.79. [CPTAC LUAD study](https://www.cbioportal.org/study/summary?id=luad_cptac_2020)",
        "Scatterplot of matched CD274 RNA and protein in 96 CPTAC lung adenocarcinoma samples. Spearman correlation is approximately 0.79."))
  }
  if (name == "STRUCTURE.md") {
    body <- c(body, related_functions(c("genColoc", "genDis", "genDrug", "genPhewas",
                                      "genTrial", "plotColoc", "plotDis", "plotDrug", "plotPhewas")))
  }
  writeLines(c(metadata(title), body), file.path(stage, guides[[name]]), useBytes = TRUE)
}

readme <- readLines("README.md", warn = FALSE)
start <- match("## Install", readme)
end <- match("## Find a workflow", readme)
stopifnot(!anyNA(c(start, end)), start < end)
quick_heading <- match("## Quick start", readme)
ora_start <- grep("^ora <- genORA", readme)
plot_start <- grep("^plotEnrich\\(ora", readme)
stopifnot(length(ora_start) == 1L, length(plot_start) == 1L,
          start < quick_heading, quick_heading < ora_start, ora_start < plot_start)

quickstart <- c(
  rewrite_links(readme[seq.int(start, quick_heading - 1L)]),
  "In RStudio, open the **Console** tab and look for the `>` prompt. Paste a code block, press Enter and wait for the prompt to return before trying the next block. If installation stops, read the last few lines for the package or download that failed.",
  "",
  "For help with a Linux source build, see the [2.0.0 release notes](https://github.com/reedliu/genekitr/releases/tag/v2.0.0#linux-source-installation).",
  "", "## Choose a build", "",
  "| I want to | Install from |",
  "| --- | --- |",
  "| Run the first offline example or [start from a DESeq2 or limma CSV](input-diagnostics.qmd#from-a-deseq2-or-limma-csv-to-a-pathway-plot) | The released GitHub tag `v2.0.0` above |",
  '| Use newer examples, such as `genORA(on_empty = "return")` or `genContext(term_id = ...)` | The GitHub `v2` branch |',
  "",
  "To use the branch, finish the installation above to get the dependencies, then run this in a fresh R session.",
  "",
  code_block(c('remotes::install_github("reedliu/genekitr", ref = "v2", upgrade = "never")',
               'packageDescription("genekitr")[c("Version", "RemoteRef", "RemoteSha")]',
               '"on_empty" %in% names(formals(genekitr::genORA))')),
  "",
  "Both builds can print `2.0.0`. The last line returns `TRUE` when your installation supports the new empty-result option. `RemoteRef` and `RemoteSha` identify GitHub installations that record them.",
  "", "## Quick start", "",
  "Run a small over-representation analysis (ORA) offline. You will get a result table, a dot plot and an Excel file.",
  "", "### 1. Prepare the inputs", "",
  "The foreground is three selected genes, a, b and c. The background is the ten genes a through j that were eligible for selection. The example defines three synthetic pathways so you can see which genes overlap.",
  "",
  code_block(readme[seq.int(match("library(genekitr)", readme), ora_start - 2L)]),
  "", "### 2. Run ORA and check the table", "",
  code_block(readme[seq.int(ora_start, plot_start - 1L)]),
  "", "Expected result", "", example_text("basic-results.md"), "",
  example_text("basic-stats.md"), "",
  "First pathway contains all three selected genes and Second pathway contains one. The third pathway has zero overlaps. Both displayed rows have adjusted P values above 0.05. The permissive cutoffs keep them visible for this tutorial.",
  "", "### 3. Draw the dot plot", "",
  code_block('plotEnrich(ora, plot_type = "dot")'), "",
  "The figure below uses the same ORA result with custom styling.", "",
  '::: {.callout-note collapse="true"}',
  "## Recreate the styled dot plot", "",
  code_block(example_text("plot-basic.R")), ":::", "",
  example_figure(
    "basic-ora.png",
    "Each dot is a pathway. Position shows fold enrichment, size shows the number of hits, and colour shows the adjusted P value. A fold enrichment of 1 marks overlap equal to the background expectation.",
    "First pathway has three hits and fold enrichment 2.5. Second pathway has one hit and fold enrichment about 0.83."
  ),
  "", "[Download the vector figure (PDF)](assets/basic-ora.pdf)", "",
  "### 4. Export the result to Excel", "",
  code_block(c('output <- file.path(tempdir(), "genekitr-ora.xlsx")',
               "exportXlsx(ora, filename = output)", "output")), "",
  "Open the file at the printed path. Give output a project folder path when you want to keep the file after closing R.",
  "", "For your own gene list, choose a matching gene-set collection and use all genes eligible for selection as the background. [Run ORA or GSEA](enrichment.qmd)",
  ""
)
writeLines(c(metadata("Install and run Genekitr"), quickstart),
           file.path(stage, "quick-start.qmd"), useBytes = TRUE)

rd_field <- function(rd, tag) {
  matches <- vapply(rd, function(x) identical(attr(x, "Rd_tag"), tag), logical(1))
  vapply(rd[matches], function(x) paste(unlist(x, use.names = FALSE), collapse = ""), character(1))
}

rd_files <- list.files("man", pattern = "\\.Rd$", full.names = TRUE)
topic_id <- function(value) {
  ifelse(value == "%>%", "pipe", tolower(value))
}
topics <- lapply(rd_files, function(path) {
  rd <- tools::parse_Rd(path, encoding = "UTF-8")
  alias <- rd_field(rd, "\\alias")
  id <- topic_id(rd_field(rd, "\\name"))
  stopifnot(length(id) == 1L, grepl("^[a-z0-9][a-z0-9._-]*$", id))
  alias_ids <- unique(topic_id(alias))
  list(rd = rd, id = id,
       alias_ids = setdiff(alias_ids[grepl("^[a-z0-9][a-z0-9._-]*$", alias_ids)], id),
       name = if (id == "pipe") "%>%" else rd_field(rd, "\\name"),
       title = rd_field(rd, "\\title"))
})
topic_ids <- vapply(topics, function(x) x$id, character(1))
stopifnot(!anyDuplicated(topic_ids))
topics <- topics[order(topic_ids)]

fragment <- tempfile(fileext = ".html")
used_anchors <- topic_ids
reference_meta <- c("---", 'title: "Function reference"', "toc: false", "---", "")
reference <- c(reference_meta, "",
               "Find an R function by its name, or search for a task in the sidebar. In each entry, read **Usage** for the call, **Arguments** for what to supply, **Value** for what comes back, and **Examples** for a starting point. To open the same help inside R, try `?genekitr::genORA`.", "")
letters <- unique(toupper(substr(sort(topic_ids), 1L, 1L)))
reference <- c(reference, paste(sprintf("[%s](#functions-%s)", letters, tolower(letters)), collapse = " · "), "")
letter <- ""
for (topic in topics) {
  initial <- toupper(substr(topic$id, 1L, 1L))
  if (initial != letter) {
    letter <- initial
    reference <- c(reference, sprintf('<span id="functions-%s"></span>', tolower(letter)), "")
  }

  tools::Rd2HTML(topic$rd, out = fragment, package = "genekitr", standalone = FALSE,
                 no_links = TRUE)
  body <- readLines(fragment, warn = FALSE, encoding = "UTF-8")[-1L]
  body <- gsub("<(/?)h3>", "<\\1h4>", body)
  body <- gsub("https://reedliu.github.io/genekitr/", "", body, fixed = TRUE)
  # Send old online-help cross-links directly to the replacement pages.
  body <- gsub('href="(expression|ppi|import-and-plot)\\.html#',
               'href="reference.html#', body)
  body <- gsub('href="genreg.html#evidence"', 'href="regulation.html#evidence"', body, fixed = TRUE)
  body <- gsub('href="genbind.html"', 'href="regulation.html#genbind"', body, fixed = TRUE)
  body <- gsub('href="genreg.html"', 'href="regulation.html#evidence"', body, fixed = TRUE)
  aliases <- setdiff(topic$alias_ids, used_anchors)
  used_anchors <- c(used_anchors, aliases)
  alias_tags <- if (length(aliases)) sprintf('<span id="%s" class="rd-alias"></span>', aliases) else character()
  reference <- c(reference, sprintf("## `%s` {#%s}", topic$name, topic$id), "",
                 "```{=html}", '<div class="rd-topic">', alias_tags, body, "</div>", "```", "")
}
writeLines(reference, file.path(stage, "reference.qmd"), useBytes = TRUE)

# Keep the old documentation paths usable without republishing the former site.
legacy <- c(
  "learning-path" = "workflows.html",
  expression = "gene-evidence.html",
  protein = "gene-evidence.html",
  "tumor-profiles" = "gene-evidence.html",
  correlation = "reference.html#gencor",
  ppi = "reference.html#genppi",
  "regulatory-regions" = "regulation.html#genbind",
  genbind = "regulation.html#genbind",
  genreg = "regulation.html#evidence",
  "import-and-plot" = "reference.html#importfgsea",
  "single-cell" = "input-diagnostics.html#from-a-single-cell-de-table-to-pathway-evidence",
  survival = "reference.html#gensurv",
  literature = "workflows.html"
)
for (page in names(legacy)) {
  target <- legacy[[page]]
  # Old pages linked individual functions by fragment. Retain those deep links.
  forward <- if (page %in% c("expression", "ppi", "import-and-plot")) {
    'window.location.hash ? "reference.html" + window.location.hash : '
  } else {
    ""
  }
  writeLines(c("<!doctype html>", '<html lang="en"><head><meta charset="utf-8">',
               "<title>Genekitr User Guide</title>",
               sprintf("<script>window.location.replace(%s\"%s\")</script>", forward, target),
               "</head><body>",
               sprintf('<a href="%s">Continue to the Genekitr User Guide</a>', target),
               "</body></html>"), file.path(stage, paste0(page, ".html")))
}

cat(length(topics), "R help topics and", length(guides), "workflow guides prepared.\n")

source("docs/site/localize.R", encoding = "UTF-8", local = TRUE)
