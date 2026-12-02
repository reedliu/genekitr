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

test_that("summary translations follow source rows and reuse successful translations", {
  snapshot <- list(
    data = data.frame(symbol = c("wg", "absent", "other"), entrezid = c("34009", "10", "20"),
                      summary = c("Wingless is a signaling protein.", NA, "The gene encodes a kinase."),
                      summary_source = c("Alliance of Genome Resources", NA, "RefSeq")),
    index = data.frame(token = c("wg", "absent", "other"), key = c("wg", "absent", "other"),
                       record = 1:3, type = "symbol"),
    version = list(date = "2026-12-01", version = "fixture")
  )
  calls <- 0L
  request <- function(path, payload, timeout) {
    expect_identical(path, "/api/chat")
    input <- jsonlite::fromJSON(payload$messages[[2L]]$content)
    expect_identical(input, list(gene_1 = snapshot$data$summary[1], gene_2 = snapshot$data$summary[3]))
    calls <<- calls + 1L
    content <- '{"gene_2":"该基因编码激酶。","gene_1":"Wingless 是一种信号蛋白。"}'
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
  args <- list(id = c("T1", "T2"), org = "fly", geneset = terms)
  source <- do.call(transId, c(args, list(addinfo = TRUE)))
  translated <- suppressMessages(do.call(transId, c(args, list(translate = TRUE))))
  restored <- translated
  restored$summary_zh <- NULL
  expect_identical(restored, source)
  expect_identical(translated$summary_zh, c("Wingless 是一种信号蛋白。", NA, "该基因编码激酶。",
                                            "Wingless 是一种信号蛋白。"))
  expect_identical(calls, 1L)
  expect_identical(suppressMessages(transId("wg", org = "fly", translate = TRUE))$summary_zh,
                   "Wingless 是一种信号蛋白。")
  expect_identical(calls, 1L)
  expect_error(transId("wg", org = "fly", translate = NA), "'translate' must be TRUE or FALSE")
})

test_that("unavailable local translation keeps the row and the English summary", {
  data <- data.frame(input_id = "TP53", entrezid = "7157", summary = "A gene summary.")
  testthat::local_mocked_bindings(
    speciesAnnotation = function(...) NULL,
    convertGeneIds = function(...) data,
    pubmedOllamaModels = function() NULL
  )
  expect_message(output <- transId("TP53", translate = TRUE), "setupPubmedModel")
  expect_identical(output$summary_zh, NA_character_)
  expect_identical(output[names(data)], data)
})
