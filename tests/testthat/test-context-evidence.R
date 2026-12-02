test_that("context cards retain healthy tissue and distinguish an unavailable atlas", {
  lookup <- function(url, query, ...) {
    if (endsWith(url, "/reference/gene")) {
      expect_identical(unname(query["gencodeVersion"]), "v26")
      return(list(data = data.frame(geneSymbol = "TP53", gencodeId = "ENSG00000141510.16")))
    }
    if (endsWith(url, "/medianGeneExpression")) {
      expect_identical(unname(query["gencodeId"]), "ENSG00000141510.16")
      return(list(data = data.frame(tissueSiteDetailId = "Liver", median = 12,
                                    ontologyId = "UBERON:0002107")))
    }
    stop("HTTP 503")
  }
  if ("package:genekitr" %in% search()) {
    testthat::local_mocked_bindings(contextJson = lookup, .package = "genekitr")
  } else {
    rlang::local_bindings(contextJson = lookup, .env = .GlobalEnv)
  }

  context <- geneContext("ENSG00000141510.18", atlas = c("gtex", "tcga"))
  expect_identical(context$atlas$gtex$status, "available")
  expect_identical(context$atlas$gtex$data$median_tpm, 12)
  expect_identical(context$atlas$tcga$status, "unavailable")
  expect_match(context$atlas$tcga$message, "503")
})

test_that("literature evidence keeps filtered hits when supplementary counts fail", {
  lookup <- function(endpoint, query, xml = FALSE) {
    q <- query[["term"]]
    expect_match(q, '"TP53"[Title/Abstract] OR "p53"[Title/Abstract]', fixed = TRUE)
    if (!grepl("glioblastoma", q, fixed = TRUE)) stop("Timeout")
    if (!grepl("Publication Type", q, fixed = TRUE)) return(list(esearchresult = list(count = "39")))
    expect_match(q, '"review"[Publication Type]', fixed = TRUE)
    expect_match(q, '"0028-0836"[ISSN]', fixed = TRUE)
    list(esearchresult = list(count = "0"))
  }
  if ("package:genekitr" %in% search()) {
    testthat::local_mocked_bindings(pubmedNcbiRequest = lookup, .package = "genekitr")
  } else {
    rlang::local_bindings(pubmedNcbiRequest = lookup, .env = .GlobalEnv)
  }
  x <- getPubmed("TP53", "glioblastoma", num = 1, evidence = TRUE, aliases = "p53",
                 publication_type = "review", journal_issn = "0028-0836")$TP53
  expect_true(is.na(x$summary$gene_hits))
  expect_equal(x$summary$context_hits, 39)
  expect_equal(x$summary$filtered_hits, 0)
  expect_match(x$count_errors$gene, "Timeout")
  expect_equal(nrow(x$papers), 0)
})

test_that("Spp1 literature requires all context concepts and can search literal phrases", {
  lookup <- function(endpoint, query, xml = FALSE) {
    list(esearchresult = list(count = "0"))
  }
  if ("package:genekitr" %in% search()) {
    testthat::local_mocked_bindings(pubmedNcbiRequest = lookup, .package = "genekitr")
  } else {
    rlang::local_bindings(pubmedNcbiRequest = lookup, .env = .GlobalEnv)
  }

  context <- c("brain", "mouse", "myelin")
  expanded <- getPubmed("Spp1", context, evidence = TRUE)$Spp1$query[["filtered"]]
  expect_match(expanded, '"Spp1"[Title/Abstract] OR "osteopontin"[Title/Abstract]',
               fixed = TRUE)
  expect_match(expanded, '"Brain"[MeSH Terms]) AND ("mouse"[Title/Abstract]', fixed = TRUE)
  expect_match(expanded, '"Mice"[MeSH Terms]) AND (myelin*[Title/Abstract]', fixed = TRUE)
  expect_match(expanded, 'OR remyelin*[Title/Abstract] OR demyelin*[Title/Abstract]', fixed = TRUE)

  strict <- getPubmed("Spp1", context, evidence = TRUE, expand = FALSE)$Spp1$query[["filtered"]]
  expect_identical(strict, paste('("Spp1"[Title/Abstract]) AND "brain"[Title/Abstract]',
                                'AND "mouse"[Title/Abstract] AND "myelin"[Title/Abstract]'))
})

test_that("natural-language PubMed searches preserve OR groups and refine the previous plan", {
  first <- list(gene = "Spp1", concepts = list("mouse", "brain", c("myelination", "remyelination")),
                exclude_reviews = TRUE, notes = character())
  interpreter <- function(question, previous, model) {
    if (is.null(previous)) return(first)
    expect_identical(previous$concepts[1:2], list("mouse", "brain"))
    previous$concepts[[3L]] <- "remyelination"
    previous
  }
  ncbi <- function(endpoint, query, xml = FALSE) list(esearchresult = list(count = "0"))
  if ("package:genekitr" %in% search()) {
    testthat::local_mocked_bindings(pubmedOllamaPlan = interpreter, pubmedNcbiRequest = ncbi,
                                    .package = "genekitr")
  } else {
    rlang::local_bindings(pubmedOllamaPlan = interpreter, pubmedNcbiRequest = ncbi,
                         .env = .GlobalEnv)
  }

  x <- getPubmed(question = "Find original studies on myelin and Spp1.", progress = FALSE)
  expect_identical(names(x), "Spp1")
  expect_match(x$Spp1$query[["filtered"]],
               '("myelination"[Title/Abstract] OR "remyelination"[Title/Abstract])', fixed = TRUE)
  expect_match(x$Spp1$query[["filtered"]], 'NOT ("Review"[Publication Type]',
               fixed = TRUE)
  y <- getPubmed(question = "Focus on remyelination", previous = x$Spp1$interpretation,
                 progress = FALSE)
  expect_identical(y$Spp1$interpretation$concepts, list("mouse", "brain", "remyelination"))
  expect_false(grepl('"myelination"[Title/Abstract]', y$Spp1$query[["filtered"]], fixed = TRUE))
  expect_error(getPubmed(question = "Find studies about myelin", progress = FALSE),
               "could not be matched")
})
