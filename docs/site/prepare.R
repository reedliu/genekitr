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
plots <- list.files("docs/v2", pattern = "\\.png$", full.names = TRUE)
stopifnot(all(file.copy(c("docs/genekitr-hex.png", plots), assets)))

guides <- c(
  "README.md" = "workflows.qmd",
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

for (name in names(guides)) {
  source <- readLines(file.path("docs/v2", name), warn = FALSE)
  stopifnot(startsWith(source[1L], "# "))
  title <- if (name == "README.md") "Basic and Pro workflows" else substring(source[1L], 3L)
  body <- rewrite_links(source[-1L])
  if (name == "README.md") {
    body[body == "### Compare two groups offline"] <- "## Compare two groups offline"
  }
  if (name == "GENE_IDS.md") {
    body <- c('<span id="geninfo"></span>', "", body)
  }
  if (name == "ENRICHMENT.md") {
    body <- c(body, related_functions(c("pathwayGenes", "pathwayReg")))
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
quickstart <- c(rewrite_links(readme[seq.int(start, end - 1L)]),
                "For help with a Linux source build, see the [2.0.0 release notes](https://github.com/reedliu/genekitr/releases/tag/v2.0.0#linux-source-installation).",
                "")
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
               "Find an R function by its name, or search for a task in the sidebar. Each entry includes the usage, arguments and examples shipped with the package.", "")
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
