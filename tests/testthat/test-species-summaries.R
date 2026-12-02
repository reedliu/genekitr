test_that("versioned model-organism summaries retain their row-level source", {
  snapshot <- list(
    data = data.frame(symbol = c("wg", "absent"), entrezid = c("34009", "10"),
                      summary = c("Wingless functional evidence.", NA),
                      summary_source = c("Alliance of Genome Resources", NA)),
    index = data.frame(token = c("wg", "absent"), key = c("wg", "absent"),
                       record = 1:2, type = "symbol"),
    version = list(date = "2026-12-01", version = "fixture")
  )
  testthat::local_mocked_bindings(speciesAnnotation = function(...) snapshot)
  ids <- c("wg", "absent", "unmapped")
  info <- genInfo(ids, org = "fly", fields = "all")
  converted <- transId(ids, org = "fly", keepNA = TRUE, addinfo = TRUE)
  expect_identical(converted$summary, info$summary)
  expect_identical(converted$summary_source, c("Alliance of Genome Resources", NA, NA))
  expect_false("summary" %in% names(transId("wg", org = "fly")))
  collection <- data.frame(term = "T", gene = c("wg", "absent"))
  terms <- transId("T", org = "fly", geneset = collection, addinfo = TRUE)
  expect_equal(terms$summary_source, c("Alliance of Genome Resources", NA))
})

test_that("explanations follow resolved gene rows and preserve their annotations", {
  snapshot <- list(
    data = data.frame(symbol = c("wg", "absent", "other"), entrezid = c("34009", "10", "20"),
                      gene_name = c("Wingless", "Adenosine kinase", NA),
                      summary = c("Wingless is a signaling protein.", NA, "The gene encodes a kinase."),
                      summary_source = c("Alliance of Genome Resources", NA, "RefSeq")),
    index = data.frame(token = c("wg", "absent", "other", "34009", "10", "20"),
                       key = c("wg", "absent", "other", "34009", "10", "20"),
                       record = rep(1:3, 2), type = rep(c("symbol", "entrezid"), each = 3)),
    version = list(date = "2026-12-01", version = "fixture")
  )
  calls <- 0L
  request <- function(path, payload, timeout) {
    expect_identical(path, "/api/chat")
    input <- jsonlite::fromJSON(payload$messages[[2L]]$content)
    calls <<- calls + 1L
    if (identical(input$gene_1, snapshot$data$gene_name[1])) {
      expect_identical(unname(input), as.list(snapshot$data$gene_name[1:2]))
      content <- '{"gene_2":"腺苷激酶","gene_1":"无翅基因"}'
    } else {
      expect_identical(unname(input), as.list(snapshot$data$summary[c(1, 3)]))
      content <- '{"gene_2":"该基因编码激酶。","gene_1":"Wingless 是一种信号蛋白。"}'
    }
    body <- list(message = list(content = content))
    list(status_code = 200L, content = charToRaw(jsonlite::toJSON(body, auto_unbox = TRUE)))
  }
  testthat::local_mocked_bindings(
    speciesAnnotation = function(...) snapshot,
    pubmedModel = function() "fixture:1b",
    pubmedOllamaModels = function() list(list(name = "fixture:1b", digest = "fixture-translation")),
    pubmedOllamaRequest = request
  )

  terms <- data.frame(term = c("T1", "T1", "T1", "T2"), gene = c("wg", "absent", "other", "wg"))
  converted <- transId(c("T1", "T2"), org = "fly", geneset = terms, addinfo = TRUE)
  explained <- suppressMessages(explainBio(converted, org = "fly"))
  expect_identical(explained$gene_name_zh, c("无翅基因", "腺苷激酶", NA, "无翅基因"))
  expect_identical(explained$summary_zh, c("Wingless 是一种信号蛋白。", NA, "该基因编码激酶。",
                                           "Wingless 是一种信号蛋白。"))
  expect_identical(explained$summary, converted$summary)
  expect_identical(attr(explained, "mapping_audit"), attr(converted, "mapping_audit"))
  expect_identical(calls, 2L)
  info <- explainBio(c("wg", "absent", "other", "unmapped"), org = "fly")
  expect_identical(info$gene_name_zh, c("无翅基因", "腺苷激酶", NA, NA))
  expect_identical(info$summary_zh, c("Wingless 是一种信号蛋白。", NA, "该基因编码激酶。", NA))
  expect_identical(info$summary_source, c("Alliance of Genome Resources", NA, "RefSeq", NA))
  expect_identical(calls, 2L)
  expect_false("translate" %in% names(formals(transId)))
  expect_false("translate" %in% names(formals(genInfo)))
  expect_error(explainBio("rs429358"), "gene IDs")
})

test_that("unavailable local model preserves the original annotation", {
  data <- data.frame(input_id = "TP53", entrezid = "7157", summary = "A gene summary.",
                     gene_name = "tumor protein p53")
  testthat::local_mocked_bindings(pubmedOllamaModels = function() NULL)
  expect_message(output <- explainBio(data), "setModel")
  expect_identical(output$summary_zh, NA_character_)
  expect_identical(output$gene_name_zh, NA_character_)
  expect_identical(output[names(data)], data)
})

test_that("enrichment explanations preserve direction and contributing genes", {
  testthat::local_mocked_bindings(
    pathwayDefinition = function(id, label) data.frame(
      term_id = id, term_name = label, definition = "A source definition.", source = "fixture"),
    pubmedModel = function() "fixture:1b",
    pubmedOllamaModels = function() list(list(name = "fixture:1b", digest = "fixture-pathway")),
    translateGeneAnnotationBatch = function(text, field, model) {
      expect_identical(field, "definition")
      rep("生物过程。", length(text))
    }
  )
  data <- data.frame(ID = "GO:0006915", Description = "Apoptotic process",
                     NES = -2, p.adjust = 0.01, core_enriched_geneID = "10/20")
  result <- suppressMessages(explainBio(list(gsea_df = data), term = "GO:0006915"))
  expect_equal(result$pathways$definition_zh, "生物过程。")
  expect_equal(result$genes$gene_id, c("10", "20"))
  expect_equal(result$evidence$rank_direction, "low ranks")
  expect_identical(result$evidence[names(data)], data)
  ora <- data.frame(ID = "GO:0006915", Description = "Apoptotic process",
                    p.adjust = 0.04, geneID = "30/40", BgRatio = "5/100")
  result <- explainBio(ora)
  expect_identical(result$evidence, ora)
  expect_equal(result$genes$gene_id, c("30", "40"))
  expect_error(explainBio(ora, "GO:0000001"), "exact term IDs")
})
