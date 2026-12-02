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

test_that("local PubMed questions use explicit topics and refine an earlier search", {
  queries <- character()
  ncbi <- function(endpoint, query, xml = FALSE) {
    queries <<- c(queries, query[["term"]])
    list(esearchresult = list(count = "0"))
  }
  if ("package:genekitr" %in% search()) {
    testthat::local_mocked_bindings(pubmedNcbiRequest = ncbi, .package = "genekitr")
  } else {
    rlang::local_bindings(pubmedNcbiRequest = ncbi, .env = .GlobalEnv)
  }

  x <- getPubmed(question = "找小鼠脑中 Spp1 与髓鞘的原始研究", progress = FALSE)$Spp1
  expect_identical(x$interpretation$concepts, list("mouse", "brain", "myelin"))
  expect_match(x$query[["filtered"]], '"Mice"[MeSH Terms]', fixed = TRUE)
  expect_match(x$query[["filtered"]], 'NOT ("Review"[Publication Type]', fixed = TRUE)

  y <- getPubmed(question = "只看再髓鞘化", previous = x$interpretation, progress = FALSE)$Spp1
  expect_identical(y$interpretation$concepts, list("mouse", "brain", "remyelination"))
  expect_true(y$interpretation$exclude_reviews)
  expect_match(y$query[["filtered"]], '"remyelination"[Title/Abstract]', fixed = TRUE)
  expect_false(grepl('"Myelin Sheath"[MeSH Terms]', y$query[["filtered"]], fixed = TRUE))

  z <- getPubmed(question = "EGFR in human lung cancer or glioblastoma", progress = FALSE)$EGFR
  expect_identical(z$interpretation$concepts, list("human", c("lung cancer", "glioblastoma")))
  expect_match(z$query[["filtered"]],
               '("lung cancer"[Title/Abstract] OR "glioblastoma"[Title/Abstract])', fixed = TRUE)

  batch <- getPubmed(question = "Spp1、Mbp 和 Plp1 在小鼠髓鞘中是否和疾病相关",
                     progress = FALSE)
  expect_identical(names(batch), c("Spp1", "Mbp", "Plp1"))
  for (gene in names(batch)) {
    entry <- batch[[gene]]
    expect_identical(entry$interpretation$concepts, list("mouse", "myelin", "disease"))
    expect_match(entry$query[["gene"]], paste0('"', gene, '"[Title/Abstract]'), fixed = TRUE)
    expect_match(entry$query[["filtered"]], '"Disease Models, Animal"[MeSH Terms]', fixed = TRUE)
  }
  narrowed <- getPubmed(question = "只看多发性硬化", previous = batch$Spp1$interpretation,
                        progress = FALSE)
  expect_identical(names(narrowed), names(batch))
  expect_identical(narrowed$Mbp$interpretation$concepts, list("mouse", "myelin", "multiple sclerosis"))
  expect_identical(pubmedQuestionPlan("Spp1, Mbp, and Plp1 in mouse myelin and disease", NULL)$gene,
                   names(batch))
  expect_identical(pubmedQuestionPlan("gene: wg in brain", NULL)$gene, "wg")
  requests <- length(queries)
  expect_message(result <- getPubmed(question = "Spp1 brain but not spinal cord", progress = FALSE),
                 "Could not interpret the full question locally")
  expect_null(result)
  expect_message(result <- getPubmed(question = "TP53 BRCA1", progress = FALSE),
                 "Could not interpret the full question locally")
  expect_null(result)
  expect_message(result <- getPubmed(question = "Find studies about myelin", progress = FALSE),
                 "Include at least one gene symbol")
  expect_null(result)
  expect_length(queries, requests)
})
