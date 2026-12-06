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
    testthat::local_mocked_bindings(contextJson = lookup,
      transId = function(id, ...) data.frame(input_id = id, symbol = "TP53"),
      .package = "genekitr")
  } else {
    rlang::local_bindings(contextJson = lookup, .env = .GlobalEnv)
  }

  context <- genContext("ENSG00000141510.18", atlas = c("gtex", "tcga"))
  expect_identical(context$atlas$gtex$status, "available")
  expect_identical(context$atlas$gtex$data$median_tpm, 12)
  expect_identical(context$atlas$tcga$status, "unavailable")
  expect_match(context$atlas$tcga$message, "503")
})

test_that("context expression shares atlas filters and reads each source once", {
  calls <- character()
  testthat::local_mocked_bindings(
    .package = "genekitr",
    transId = function(id, ...) data.frame(input_id = id, symbol = id),
    exprBrainSpan = function(ids) {
      calls <<- c(calls, "dev")
      exprRows(1L, ids, "SYN1", c("hippocampus", "amygdala"), c(4, 2), c("12 pcw", "16 pcw"))
    },
    exprImmune = function(ids) {
      calls <<- c(calls, "immune")
      exprRows(1L, ids, "SYN1", c("CD8 T cells", "B cells"), c(8, 1))
    }
  )
  x <- genContext("SYN1", atlas = c("dev", "immune"), tissue = "Hippocampus", cell = "CD8 T cells")
  expect_identical(calls, c("dev", "immune"))
  expect_identical(x$evidence$context, c("Hippocampus", "CD8 T cells"))
  expect_identical(x$evidence$basis, rep("Separate query", 2))
  expect_true(all(is.na(x$evidence$n)))
  expect_identical(x$atlas$dev$data, suppressMessages(
    genExpr("SYN1", atlas = "dev", tissue = "Hippocampus", output = "full")))
  expect_identical(x$atlas$immune$data, suppressMessages(
    genExpr("SYN1", atlas = "immune", cell = "CD8 T cells", output = "full")))
  failed <- genContext("SYN1", atlas = c("dev", "immune"), tissue = "unknown", cell = "CD8 T cells")
  expect_identical(failed$atlas$dev$status, "unavailable")
  expect_identical(failed$atlas$immune$status, "available")
})

test_that("batch context saves completed sources and reports what to retry", {
  requests <- character()
  failed <- TRUE
  testthat::local_mocked_bindings(
    transId = function(id, ...) data.frame(input_id = id, symbol = id),
    contextExpression = function(ids, atlas, ...) {
      requests <<- c(requests, atlas)
      if (atlas == "dev" && failed) stop("HTTP 503")
      lapply(ids, function(id) list(source = atlas, dataset = atlas, status = "available",
        gene = id, data = data.frame(gene = id, expression = 1)))
    },
    getPubmed = function(...) stop("PubMed request timed out"),
    .package = "genekitr")
  ids <- c("MBP", "TCF7L2")
  x <- genContext(ids, atlas = c("gtex", "dev"), tissue = "brain", literature = "myelin")
  expect_identical(x$genes$MBP$atlas$gtex$data$gene, "MBP")
  expect_identical(x$genes$TCF7L2$atlas$dev$status, "unavailable")
  expect_identical(x$problems$source, rep(c("dev", "PubMed"), 2L))
  expect_match(x$problems$message[1L], "503")
  path <- exportXlsx(x, filename = tempfile(fileext = ".xlsx"))
  expect_true("problems" %in% openxlsx::getSheetNames(path))
  settings <- openxlsx::read.xlsx(path, "run_settings")
  expect_identical(settings$parameter, c("atlas", "atlas", "tissue", "literature"))
  expect_equal(settings$index, c(1L, 2L, 1L, 1L))
  expect_identical(settings$value, c("gtex", "dev", "brain", "myelin"))

  failed <- FALSE
  recovered <- retryContext(x, source = "dev")
  expect_identical(recovered$genes$MBP$atlas$gtex, x$genes$MBP$atlas$gtex)
  expect_identical(recovered$genes$TCF7L2$atlas$dev$status, "available")
  expect_identical(recovered$problems$source, rep("PubMed", 2L))
  expect_identical(retryContext(recovered, "dev"), recovered)
  retry <- subset(x$problems, source == "dev")
  y <- genContext(retry$gene, atlas = unique(retry$source), tissue = "brain")
  expect_identical(requests, c("gtex", "dev", "dev", "dev"))
  expect_identical(y$evidence$status, rep("Available", 2L))
  expect_null(y$problems)
})

test_that("context counts complete assays per sample, gene and cohort", {
  testthat::local_mocked_bindings(
    transId = function(id, ...) data.frame(input_id = id, symbol = id), .package = "genekitr")
  variants <- data.frame(gene = "JAK1", sample = c("A", "B", "C", "D"),
    patient = c("P1", "P2", "P3", "P4"), sample_type = "Metastatic",
    status = c(rep("no_mutation_reported", 3), "not_profiled"),
    expression_CD274 = c(1, 2, NA, 0), methylation_cg02823866 = c(NA, 0, 0.5, 0),
    cna_CD274 = c(0, 0, NA, 0), expression_B2M = c(1, 2, 3, 4))
  attr(variants, "provenance") <- list(study = "SKCM", mutation_profile = "mutations")
  protein <- data.frame(gene = "CD274", sample = c("A", "B", "C"),
    patient = c("P1", "P2", "P3"), sample_type = "Primary",
    protein = c(0, 1, NA), rna = c(1, NA, 2))
  attr(protein, "provenance") <- list(study = "LUAD", protein_profile = "protein")
  context <- genContext("CD274", variants = variants, protein = protein)
  skcm <- subset(context$evidence, source == "SKCM")
  luad <- subset(context$evidence, source == "LUAD")
  expect_equal(skcm$n, c(3L, 2L, 2L, 2L, 1L))
  expect_true(all(skcm$total == 4L))
  expect_false(any(grepl("B2M", skcm$assay)))
  expect_equal(luad$n, c(2L, 1L))
  expect_identical(attr(context$variants, "provenance"), attr(variants, "provenance"))
  expect_identical(genContext("EGFR", protein = protein)$evidence$status, "No sample rows")
  expect_error(genContext("Cd274", protein = protein, org = "mouse"), "is human")
  expect_error(genContext("CD274", variants = variants[c(1, 1), ]), "sample table")
})

test_that("context uses cancer codes for Xena and preserves cBioPortal details", {
  testthat::local_mocked_bindings(
    .package = "genekitr",
    transId = function(id, ...) data.frame(input_id = id, symbol = id),
    exprXena = function(ids, study) {
      expect_identical(study, "SKCM")
      data <- exprRows(1L, ids, "CD274", study, 4.9, n = 369)
      data$sample_type <- "Metastatic"
      list(data = data)
    },
    contextAtlas = function(gene_id, atlas, study) {
      list(dataset = study, data = data.frame(sample_id = "sample"))
    }
  )
  x <- genContext("CD274", atlas = "tcga", study = "SKCM")
  expect_identical(genContext("CD274", study = "SKCM")$evidence, x$evidence)
  expect_identical(x$evidence$context, "SKCM")
  expect_identical(x$atlas$tcga$unit, "log2(norm_value + 1)")
  expect_identical(x$atlas$tcga$data$sample_type, "Metastatic")
  expect_identical(genContext("CD274", atlas = "tcga")$atlas$tcga$dataset,
                   "brca_tcga_pan_can_atlas_2018")
  legacy <- genContext("CD274", atlas = "tcga", study = "skcm_tcga_pan_can_atlas_2018")
  expect_identical(legacy$atlas$tcga$data$sample_id, "sample")
})

test_that("a gene-only context previews default atlas evidence and keeps source links", {
  requested <- character()
  testthat::local_mocked_bindings(
    transId = function(id, ...) data.frame(input_id = id, symbol = id),
    contextAtlas = function(gene_id, atlas, study) {
      requested <<- atlas
      list(gene = gene_id, dataset = "GTEx v8", status = "available",
           url = "https://gtexportal.org/home/")
    },
    .package = "genekitr"
  )
  x <- genContext("TP53")
  expect_identical(requested, "gtex")
  expect_identical(x$evidence$source_url, "https://gtexportal.org/home/")
  expect_output(expect_identical(print(x), x), "Gene context \\| TP53")
  expect_output(print(x), "Separate query")
  expect_error(print(x, n = -1), "nonnegative integer")
})

test_that("batch context maps once, preserves input order and marks empty or ambiguous inputs", {
  calls <- 0L
  testthat::local_mocked_bindings(
    transId = function(id, ...) {
      data.frame(input_id = c(id, "SHARED"),
                 symbol = c(unname(c("29126" = "CD274", "SHARED" = "A")[id]), "B"))
    },
    exprBrainSpan = function(ids) {
      calls <<- calls + 1L
      i <- which(ids == "CD274")
      exprRows(i, ids[i], "CD274", "hippocampus", 3, "12 pcw")
    }, .package = "genekitr")
  p <- data.frame(gene = c("CD274", "INS"), sample = c("a", "b"), patient = c("p1", "p2"),
                  sample_type = "Primary", rna = c(2, 3), protein = c(4, NA_real_))
  attr(p, "provenance") <- list(study = "LUSC", protein_profile = "protein")
  input <- c("cd274", "29126", "SHARED", NA_character_, "INS", "unknown")
  x <- genContext(input, protein = p, atlas = "dev")
  expect_identical(x$mapping$input_id, input)
  expect_identical(x$mapping$status,
    c("source_match", "annotation_match", "ambiguous", "missing_input", "source_match", "unmatched"))
  expect_identical(x$mapping$candidates[3], "A | B")
  expect_identical(calls, 1L)
  expect_identical(names(x$genes), c("CD274", "INS", "unknown"))
  expect_identical(x$genes$INS$evidence$status, c("No measurements", "No complete pairs", "No record"))
  expect_true(all(c("Ambiguous gene ID", "Missing gene ID", "Unmatched gene ID") %in% x$evidence$status))
  folder <- file.path(withr::local_tempdir(), "\u73B0\u573A \u5206\u6790")
  filename <- file.path(folder, "\u5019\u9009\u57FA\u56E0.xlsx")
  path <- exportXlsx(x, filename = filename)
  expect_true(file.exists(filename))
  expect_true(all(c("evidence", "mapping", "protein", "rna_dev", "source_details") %in%
                    openxlsx::getSheetNames(path)))
  saved <- openxlsx::read.xlsx(path, "mapping", skipEmptyRows = FALSE)
  expect_identical(saved$input_id, input)
  expect_true("LUSC" %in% openxlsx::read.xlsx(path, "source_details")$value)
  settings <- openxlsx::read.xlsx(path, "run_settings")
  expect_identical(settings$value[settings$parameter == "atlas"], "dev")
  software <- attr(x, "provenance")$software
  expect_identical(software$genekitr, as.character(utils::packageVersion("genekitr")))
  expect_identical(software$R, as.character(getRversion()))
  info <- attr(x, "provenance")
  info$software$genekitr <- "1.3.0.9038"
  attr(x, "provenance") <- info
  path <- exportXlsx(x, filename = filename)
  sources <- openxlsx::read.xlsx(path, "source_details")
  expect_identical(subset(sources, section == "Genekitr" & field == "version")$value, "1.3.0.9038")
  expect_identical(subset(sources, section == "Excel export" & field == "genekitr")$value, software$genekitr)
  info$software <- NULL
  attr(x, "provenance") <- info
  attr(x, "request") <- NULL
  path <- exportXlsx(x, filename = filename)
  expect_false("run_settings" %in% openxlsx::getSheetNames(path))
  expect_false(any(with(openxlsx::read.xlsx(path, "source_details"),
                       section == "Genekitr" & field == "version")))
})

test_that("biosample search keeps other catalogs when a service is unavailable", {
  testthat::local_mocked_bindings(
    exprBiosamples = function(source, org, id) biosampleRows("Liver", "tissue", source),
    genQtl = function(...) stop("HTTP 503"),
    protBiosamples = function(org, condition) {
      data.frame(name = "Liver", type = "tissue", source = "prot", condition = condition,
                 study = if (condition == "normal") NA_character_ else "LIHC")
    }, .package = "genekitr")
  x <- listBiosamples("liver", id = "CD274")
  expect_identical(x$source, c("gtex", "qtl", "prot", "prot"))
  expect_identical(x$status[2], "Unavailable")
  expect_match(x$message[2], "503")
  expect_identical(x$call[1], 'genExpr("CD274", atlas = "gtex", tissue = "Liver", org = "human")')
  expect_match(x$call[4], 'study = "LIHC"')
  expect_true(all(x$species == "human"))
  expect_identical(x$assay, c("RNA", "eQTL", "Protein", "Protein"))
  expect_identical(x$condition, c("normal", NA_character_, "normal", "disease"))
  mouse <- listBiosamples("\u8111", source = "region", org = "mouse", id = "Tcf7l2", details = TRUE)
  expect_identical(mouse$stage, regionForebrainCatalog()$stage)
  expect_match(mouse$call[1L], 'stage = "E11.5"')
  expect_identical(names(listBiosamples("liver", source = "gtex")), c("name", "type", "source"))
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

test_that("question searches use an installed local model and preserve the requested genes", {
  present <- FALSE
  calls <- character()
  make_response <- function(body) {
    list(status_code = 200L, content = charToRaw(jsonlite::toJSON(body, auto_unbox = TRUE)))
  }
  request <- function(path, payload = NULL, timeout = 5, on_data = NULL) {
    calls <<- c(calls, path)
    if (path == "/api/tags") {
      models <- if (present) list(list(name = "qwen2.5:1.5b")) else list()
      return(make_response(list(models = models)))
    }
    if (path == "/api/pull") {
      expect_identical(payload$model, "qwen2.5:1.5b")
      expect_true(payload$stream)
      present <<- TRUE
      on_data(charToRaw('{"status":"success"}\n'))
      return(list(status_code = 200L))
    }
    expect_identical(path, "/api/chat")
    expect_false(payload$think)
    question <- utils::tail(payload$messages, 1L)[[1L]]$content
    plan <- if (grepl("只看多发性硬化", question, fixed = TRUE)) {
      '{"gene":["Spp1","Mbp"],"concepts":[["multiple sclerosis"]],"replace":[3],"exclude_reviews":false,"notes":[]}'
    } else if (question == "Find CFTR in ferret airway organoids") {
      '{"gene":["CFTR"],"concepts":[["ferret"],["airway organoids"]],"exclude_reviews":false,"notes":[]}'
    } else {
      '{"gene":["spp1","Mbp"],"concepts":[["mouse"],["myelin"],["disease"]],"exclude_reviews":false,"notes":[]}'
    }
    make_response(list(message = list(content = plan)))
  }
  ncbi <- function(endpoint, query, xml = FALSE) list(esearchresult = list(count = "0"))
  if ("package:genekitr" %in% search()) {
    testthat::local_mocked_bindings(pubmedOllamaRequest = request, pubmedNcbiRequest = ncbi,
                                    .package = "genekitr")
  } else {
    rlang::local_bindings(pubmedOllamaRequest = request, pubmedNcbiRequest = ncbi,
                         .env = .GlobalEnv)
  }
  withr::local_envvar(c(R_USER_CONFIG_DIR = withr::local_tempdir()))
  old <- options(genekitr.pubmed_model = NULL)
  on.exit(options(old))
  question <- "Spp1 和 Mbp 在小鼠髓鞘疾病中的研究"
  expect_message(empty <- getPubmed(question = question, progress = FALSE), "setModel")
  expect_null(empty)
  expect_identical(calls, "/api/tags")
  expect_message(ready <- setModel("qwen2.5:1.5b"), "Local PubMed model is ready")
  expect_true(ready)
  expect_error(setModel("qwen:cloud"), "Choose a local")

  result <- getPubmed(question = question, progress = FALSE)
  expect_identical(names(result), c("Spp1", "Mbp"))
  expect_match(result$Mbp$query[["filtered"]], '"Disease Models, Animal"[MeSH Terms]', fixed = TRUE)
  refined <- getPubmed(question = "只看多发性硬化", previous = result$Spp1$interpretation,
                       progress = FALSE)
  expect_identical(names(refined), names(result))
  expect_identical(refined$Mbp$interpretation$concepts, list("mouse", "myelin", "multiple sclerosis"))
  expect_match(refined$Mbp$query[["filtered"]], '"multiple sclerosis"[Title/Abstract]', fixed = TRUE)
  novel <- getPubmed(question = "Find CFTR in ferret airway organoids", progress = FALSE)$CFTR
  expect_match(novel$query[["filtered"]], '"airway organoids"[Title/Abstract]', fixed = TRUE)
  expect_message(unverified <- getPubmed(question = "Find TP53 in liver", progress = FALSE),
                 "could not verify all gene symbols")
  expect_null(unverified)
})

test_that("setup saves the selected local model after a successful download", {
  withr::local_envvar(c(R_USER_CONFIG_DIR = withr::local_tempdir()))
  withr::local_options(genekitr.pubmed_model = NULL)
  installed <- list()
  testthat::local_mocked_bindings(
    pubmedOllamaModels = function() installed,
    pubmedPullModel = function(model, progress) {
      expect_identical(model, "qwen3:8b")
      installed <<- list(list(name = model))
    }
  )
  expect_identical(pubmedModel(), "qwen2.5:1.5b")
  expect_true(suppressMessages(setModel("qwen3:8b", progress = FALSE)))
  options(genekitr.pubmed_model = NULL)
  expect_identical(pubmedModel(), "qwen3:8b")
  expect_true(suppressMessages(setModel("qwen3:8b", progress = FALSE)))
})

test_that("model downloads update one progress bar from partial Ollama events", {
  failure <- NULL
  request <- function(path, payload = NULL, timeout = 5, on_data = NULL) {
    expect_identical(path, "/api/pull")
    expect_true(payload$stream)
    on_data(charToRaw('{"status":"pulling manifest"}\n{"status":"pulling a","digest":"sha256:a",'))
    on_data(charToRaw('"total":80,"completed":20}\n{"status":"pulling a","digest":"sha256:a","total":80,"completed":40}\n'))
    on_data(charToRaw('{"status":"pulling b","digest":"sha256:b","total":20,"completed":20}\n'))
    if (!is.null(failure)) {
      on_data(charToRaw(paste0(jsonlite::toJSON(list(error = failure), auto_unbox = TRUE), "\n")))
    } else {
      on_data(charToRaw('{"status":"verifying sha256 digest"}\n{"status":"success"}'))
    }
    list(status_code = 200L)
  }

  if ("package:genekitr" %in% search()) {
    testthat::local_mocked_bindings(pubmedOllamaRequest = request, .package = "genekitr")
  } else {
    rlang::local_bindings(pubmedOllamaRequest = request, .env = .GlobalEnv)
  }

  expect_message(output <- utils::capture.output(pubmedPullModel("qwen2.5:1.5b", progress = TRUE)),
                 "Verifying and saving the model.")
  expect_match(paste(output, collapse = ""), "25%.*50%.*60%.*100%")
  expect_length(utils::capture.output(pubmedPullModel("qwen2.5:1.5b", progress = FALSE)), 0L)
  failure <- "network unavailable"
  error <- expect_error(utils::capture.output(pubmedPullModel("qwen2.5:1.5b", progress = TRUE)),
                        "could not download")
  expect_match(conditionMessage(error), "#if-the-model-download-fails", fixed = TRUE)
  failure <- "Get \"https://example.test/path?token=redacted\": redirect target not allowed: example.test resolves to non-public 198.18.1.1"
  error <- tryCatch(pubmedPullModel("qwen2.5:1.5b", progress = FALSE), error = identity)
  expect_match(conditionMessage(error), "resolved to a non-public IP", fixed = TRUE)
  expect_match(conditionMessage(error), "#if-the-model-download-fails", fixed = TRUE)
  expect_false(grepl("token=", conditionMessage(error), fixed = TRUE))
})
