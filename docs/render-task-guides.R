# Run from the repository root with Rscript docs/render-task-guides.R.
# The examples and stylesheet are maintained in docs/reference.Rmd.
pages <- list(
  "learning-path" = "Learn Genekitr with worked examples",
  "gene-ids" = c("Map IDs and look up genes", "transid", "geninfo", "transprobe",
                 "auditid", "scoreid", "compareid"),
  "expression" = c("Look up RNA expression", "listbiosamples", "liststudies", "genexpr", "plotexpr"),
  "ppi" = c("Find protein interaction partners", "genppi", "plotppi"),
  "protein" = c("Look up protein abundance", "genprot", "plotprot"),
  "variants" = c("Look up variants and associations", "annotatesnp", "genqtl",
                 "plotqtl", "gengwas", "plotgwas", "genphewas", "plotphewas", "gencoloc", "plotcoloc",
                 "gendis", "plotdis", "gendrug", "gentrial", "plotdrug"),
  "gene-evidence" = c("Review a candidate gene list", "gencontext", "exportxlsx"),
  "literature" = c("Find papers and explain genes or pathways", "getpubmed",
                   "setmodel", "explainbio"),
  "enrichment" = c("Run and compare enrichment", "genora", "gengsea", "checkenrich",
                   "prepareora", "preparegsea", "compareora", "comparegsea",
                   "gseapathway", "pathwaygenes", "pathwayreg", "compareanno", "simplifygo", "exportenrich"),
  "import-and-plot" = c("Import and plot results", "importcp", "importpanther",
                        "importshinygo", "importfgsea", "importgprofiler", "asenrich", "plotenrich", "plotupdown",
                        "plotgsea", "plotvenn", "plotvolcano", "plottheme"),
  "single-cell" = c("Analyze single-cell data by sample", "cellbulk", "cellde",
                     "cellenrich"),
  "correlation" = c("Test correlation in matched samples", "gencor", "plotcor"),
  "survival" = c("Analyze survival by gene expression", "gensurv", "plotsurv"),
  "tumor-profiles" = c("Compare tumor molecular profiles", "genmut", "plotmut",
                       "genmuteffect"),
  "regulatory-regions" = c("Inspect regulatory regions and candidate targets",
                            "genregion", "plotregion", "genlink", "plotlink")
)

render_guides <- function() {
  docs <- normalizePath("docs", mustWork = TRUE)
  reference <- readLines(file.path(docs, "reference.Rmd"), encoding = "UTF-8")
  first_heading <- match("# Install the V2 preview {#install-the-v2-preview .unnumbered}",
                         reference)
  header <- reference[seq_len(first_heading - 1L)]
  header <- header[!grepl("^subtitle: ", header)]
  header <- sub("number_sections: true", "number_sections: false", header, fixed = TRUE)

  headings <- grep("^#{1,2} .+ \\{#[a-z0-9-]+\\}$", reference)
  anchors <- sub("^.*\\{#([a-z0-9-]+)\\}$", "\\1", reference[headings])
  sections <- Map(
    function(start, end) reference[seq.int(start, end)],
    headings, c(headings[-1L] - 1L, length(reference))
  )
  names(sections) <- anchors

  workflows <- readLines(file.path(docs, "task-workflows.md"), encoding = "UTF-8")
  starts <- grep("^## .+ \\{#[a-z0-9-]+-workflow\\}$", workflows)
  slugs <- sub("^.*\\{#([a-z0-9-]+)-workflow\\}$", "\\1", workflows[starts])
  walkthroughs <- Map(function(start, end) workflows[seq.int(start, end)],
                      starts, c(starts[-1L] - 1L, length(workflows)))
  names(walkthroughs) <- slugs
  stopifnot(!anyDuplicated(slugs), setequal(slugs, names(pages)))
  nav <- paste(
    "[Task index](https://github.com/reedliu/genekitr#basic) · [Learning path](learning-path.html) ·",
    "[Install the V2 preview](reference.html#install-the-v2-preview)"
  )

  input <- tempfile("task-guide-", tmpdir = docs, fileext = ".Rmd")
  on.exit(unlink(input), add = TRUE)
  for (slug in names(pages)) {
    page <- pages[[slug]]
    anchors <- page[-1L]
    missing <- setdiff(anchors, names(sections))
    if (length(missing)) {
      stop("Unknown reference sections: ", paste(missing, collapse = ", "))
    }

    page_header <- sub("^title: .*$", sprintf('title: "%s"', page[1L]), header)
    if (slug == "import-and-plot") {
      page_header <- page_header[!grepl("^(author|date): ", page_header)]
      page_header <- sub("toc: true", "toc: false", page_header, fixed = TRUE)
      page_nav <- c(nav, "",
                    "[Import an ORA result](#importcp) · [Plot a ranked pathway](#plotgsea) · [Make a volcano plot](#plotvolcano)")
    } else {
      page_nav <- nav
    }
    body <- c(walkthroughs[[slug]], "", unlist(sections[anchors], use.names = FALSE))
    writeLines(enc2utf8(c(page_header, page_nav, "", body)), input, useBytes = TRUE)
    html <- rmarkdown::render(input, output_file = paste0(slug, ".html"),
                              envir = new.env(), quiet = TRUE)
    output <- readLines(html, encoding = "UTF-8")
    css <- grepl("^code span\\.", output)
    output[css] <- trimws(output[css], which = "right")
    writeLines(enc2utf8(output), html, useBytes = TRUE)
  }
}

render_guides()
