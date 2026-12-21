test_that("genReg joins study metadata and distinguishes absent tests from zero responses", {
  reference <- list(
    provenance = list(schema = 1L, preview = FALSE),
    edges = data.frame(gene = "A", regulator = c("ACT", "REP", "MIX", "NONE"),
                       collectri = c("activation", "repression", "mixed", "activation")),
    experiments = data.frame(dataset = paste0("D", 1:8),
      regulator = c("ACT", "ACT", "ACT", "REP", "MIX", "ACT", "UNLISTED", "REP"),
      regulator_ensembl = "ENSG00000000001",
      cell = c(rep("HCT 116", 5), "HeLa", "HCT 116", "HCT 116"),
      tissue = "Large_Intestine", method = rep("shRNA", 8),
      perturbation = c("Knock_down", "Knock_out", "mutation", rep("Knock_down", 5)),
      n_samples = 4L, n_control = 2L, n_treated = 2L, accession = "GSE123",
      accession_url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE123",
      status = "modeled"),
    effects = data.frame(gene = "A", dataset = paste0("D", 1:8),
      log2fc = c(-2, 3, -1, 2, -1, -7, -2, -2), padj = c(rep(0.01, 7), 0.4))
  )
  withr::local_options(genekitr.reg_reference = NULL, genekitr.reg_endpoint = NULL)
  local_mocked_bindings(regOnlineReference = function(endpoint, genes, cell, direction, source, species, ...) {
    expect_identical(endpoint, "https://genekitgulation-lhqgnjsyas.cn-shenzhen.fcapp.run")
    expect_identical(source, "gpsadb")
    reference
  })
  simple <- genReg(" a ", cell = "hct116", source = "gpsadb", direction = "upstream")
  expect_identical(subset(simple, regulator == "ACT")$significant, "3/3")
  expect_identical(subset(simple, regulator == "ACT")$direction_agreement, "1 agree / 1 disagree")
  expect_identical(subset(simple, regulator == "REP")$significant, "1/2")
  expect_identical(subset(simple, regulator == "MIX")$direction_agreement, NA_character_)
  expect_identical(subset(simple, regulator == "NONE")$significant, "0/0")
  expect_identical(subset(simple, regulator == "NONE")$response, "Not tested")
  full <- genReg("A", cell = "hct116", source = "gpsadb", direction = "upstream", output = "full")
  expect_equal(nrow(full), 5L)
  expect_true(all(vapply(full$metadata, function(study) {
    identical(study$cell, "HCT 116") && identical(study$n_treated, 2L)
  }, logical(1L))))
  expect_identical(full$metadata[[1L]]$accession, "GSE123")
  expect_message(partial <- genReg("A", cell = "hct", source = "gpsadb", direction = "upstream", output = "full"),
                 "matched.*HCT 116")
  expect_identical(lapply(partial, identity), lapply(full, identity))
  expect_identical(attr(simple, "provenance")$query_source, "GPSAdb")
  expect_false(any(c("accession", "accession_url", "study_title", "regulator_ensembl", "cell") %in% names(full)))
  expect_identical(full$evidence[match(c("D1", "D2", "D3"), full$dataset)],
                   c("supporting", "opposing", "not_comparable"))
  expect_error(genReg("ENSG00000141510"), "human gene symbols")
})

test_that("regulation biosample discovery reads the selected regulator's index", {
  withr::local_options(genekitr.reg_reference = NULL)
  local_mocked_bindings(regOnlineReference = function(endpoint, genes, cell, direction, source, species,
                                                     catalogue) {
    expect_true(catalogue)
    expect_identical(direction, "downstream")
    expect_identical(genes, "YY1")
    expect_identical(source, "knocktf")
    data.frame(cell = c("C2C12", "Skeletal muscle", "Liver"),
               status = c("modeled", "modeled", "unsupported"))
  })
  expect_identical(listBiosamples("muscle", "reg", org = "mouse", id = "Yy1")$name, "Skeletal muscle")
})

test_that("the bundled Genekitr preview resolves D26005 offline", {
  path <- system.file("extdata", "regulation", "reference.rds", package = "genekitr")
  withr::local_options(genekitr.reg_reference = path)
  expect_message(x <- genReg("CDKN1A", cell = "iPSCs", direction = "upstream", output = "full"),
                 "5 modeled GPSAdb datasets")
  row <- subset(x, dataset == "D26005")
  expect_identical(row$regulator, "CREBBP")
  expect_identical(row$metadata[[1L]]$accession, "GSE250567")
  expect_identical(as.integer(c(row$n_control, row$metadata[[1L]]$n_control,
                                row$n_treated, row$metadata[[1L]]$n_treated)), c(5L, 6L))
  expect_equal(row$log2fc, -1.7425, tolerance = 1e-4)
  evidence <- suppressMessages(regEvidence(x, "CDKN1A", "CREBBP"))
  expect_identical(evidence$dataset[evidence$dataset %in% "D26005"], "D26005")
  expect_true(any(grepl("GSE250567", evidence$original_url, fixed = TRUE)))
})

test_that("genReg finds downstream responses without curated edges", {
  path <- system.file("extdata", "regulation", "reference.rds", package = "genekitr")
  withr::local_options(genekitr.reg_reference = path)
  down <- suppressMessages(genReg("CDKN1A", direction = "downstream", output = "full"))
  expect_setequal(down$dataset, c("D22430", "D25875"))
  expect_true(all(down$regulator == "CDKN1A" & down$gene != "CDKN1A"))
  expect_false("collectri" %in% names(down))
  expect_true(all(down$evidence == "no_reference"))
  filtered <- suppressMessages(genReg("CDKN1A", cell = "IMR-90", direction = "downstream"))
  expect_true(nrow(filtered) > 0L && all(startsWith(filtered$significant, "1/")))
  expect_setequal(filtered$gene, down$gene[down$cell == "IMR-90"])
  both <- suppressMessages(genReg("CDKN1A", direction = "both"))
  expect_setequal(both$direction, c("upstream", "downstream"))
  expect_false("query" %in% names(both))
  expect_true(all(ifelse(both$direction == "upstream", both$gene, both$regulator) == "CDKN1A"))
})

test_that("genReg combines database responses and flags overlapping contrasts", {
  reference <- function(dataset, effect, padj, knocktf = FALSE) {
    effects <- data.frame(gene = "A", dataset = dataset, log2fc = effect, padj = padj)
    list(provenance = list(schema = 2L, resource = if (knocktf) "KnockTF" else "GPSAdb",
                           version = paste0("release-", dataset)),
         edges = data.frame(gene = "A", regulator = "B", collectri = "activation"),
         experiments = data.frame(dataset = dataset, regulator = "B", status = "modeled",
           cell = "HepG2", tissue = NA_character_, regulator_ensembl = "ENSG00000000001",
           method = "shRNA", perturbation = "Knock_down", n_samples = 6L, n_control = 3L,
           n_treated = 3L, gpsadb_candidate = if (knocktf) "D1;D99" else NA_character_),
         effects = effects, downstream = effects)
  }
  withr::local_options(genekitr.reg_reference = NULL)
  offline <- FALSE
  local_mocked_bindings(regOnlineReference = function(endpoint, genes, cell, direction, source, species, ...) {
    expect_identical(direction, "both")
    if (source == "knocktf" && offline) stop("HTTP 429")
    if (source == "gpsadb") reference("D1", -2, 0.02) else reference("DataSet_02_01", 1, 0.01, TRUE)
  })
  result <- suppressMessages(genReg(c("b", "a")))
  expect_false("query" %in% names(result))
  expect_identical(result$direction, c("downstream", "upstream"))
  expect_identical(result$source, rep("GPSAdb | knockTF", 2L))
  expect_identical(result$response, rep("1 up / 1 down", 2L))
  expect_identical(result$significant, rep("2/2", 2L))
  expect_identical(result$direction_agreement, rep("1 agree / 1 disagree", 2L))
  expect_named(attr(result, "provenance")$sources, c("GPSAdb", "knockTF"))
  full <- suppressMessages(genReg(c("B", "A"), output = "full"))
  expect_identical(full$source, rep(c("knockTF", "GPSAdb"), 2L))
  expect_identical(full$overlap_candidate, rep(TRUE, 4L))
  expect_identical(full$dataset, rep(c(NA_character_, "D1"), 2L))
  offline <- TRUE
  expect_message(partial <- genReg(c("b", "a"), progress = FALSE), "Some regulation data")
  expect_identical(partial$significant, rep("1/1", 2L))
  issues <- attr(partial, "problems")
  expect_identical(issues$source, "knocktf")
  expect_identical(issues$message, "HTTP 429")
  expect_identical(as.list(parse(text = issues$call)[[1L]])$source, "knocktf")
})

test_that("regulation downloads retry only failed requests and keep validated replies", {
  seen <- list()
  accepted <- integer()
  retries <- 0L
  local_mocked_bindings(regSendWave = function(endpoint, action, payloads, attempt, pool) {
    seen[[length(seen) + 1L]] <<- unlist(payloads)
    lapply(payloads, function(key) {
      if (key == 2L && attempt == 1L) return(list(error = "Timeout with 0 bytes received"))
      if (key == 3L && attempt < 3L) return(list(response = list(status_code = 503L)))
      list(response = list(status_code = 200L, content = charToRaw(sprintf('{"key":%d}', key))))
    })
  })
  accept <- function(i, response) {
    expect_identical(i, response$key)
    accepted <<- c(accepted, i)
  }
  expect_true(regTransfer("unused", "shards", as.list(1:4), accept,
                          function() retries <<- retries + 1L, "downstream", NULL))
  expect_identical(seen, list(1:3, 2:3, 3L, 4L))
  expect_identical(accepted, 1:4)
  expect_identical(retries, 2L)
})

test_that("regulation downloads stop at the quota and request a refresh on version changes", {
  status <- 429L
  content <- charToRaw('{"error":"monthly_download_limit"}')
  calls <- 0L
  local_mocked_bindings(regSendWave = function(...) {
    calls <<- calls + 1L
    list(list(response = list(status_code = status, content = content)))
  })
  fetch <- function() regTransfer("unused", "manifest", list(NULL), function(...) stop("accept"),
                                  function() stop("retry"), "manifest", NULL)
  expect_error(fetch(), "monthly download limit.*after the quota resets")
  content <- charToRaw('{"error":"rate_limit"}')
  expect_error(fetch(), "HTTP 429.*Retry later")
  status <- 409L
  expect_false(fetch())
  expect_identical(calls, 3L)
})

test_that("genReg online requests resume from validated shards in the same session", {
  genes <- paste0("GENE", 1:24)
  keys <- unique(vapply(genes, function(gene) {
    substr(digest::digest(gene, algo = "xxhash32", serialize = FALSE), 1L, 2L)
  }, character(1L)))
  seen <- character()
  interrupted <- FALSE
  template <- regReference()
  shard <- lapply(template[c("edges", "effects", "experiments")], function(table) table[FALSE, ])
  local_mocked_bindings(
    regReadShard = function(value) shard,
    regTransfer = function(endpoint, action, payloads, accept, on_retry, label, pool) {
      if (action == "manifest") {
        accept(1L, list(version = "2026.12.04-abcdef123456", provenance = list(schema = 2L),
                        upstream = as.list(keys)))
      } else {
        for (i in seq_along(payloads)) {
          request <- unlist(payloads[[i]]$keys, use.names = FALSE)
          seen <<- c(seen, request)
          accept(i, list(shards = stats::setNames(as.list(request), request)))
          if (!interrupted) {
            interrupted <<- TRUE
            stop("Connection interrupted")
          }
        }
      }
      TRUE
    }
  )
  download <- function() regOnlineReference("https://cache-resume.example", genes, NULL,
                                              "upstream", "knocktf", "mouse")
  expect_error(download(), "Connection interrupted")
  expect_length(seen, 8L)
  expect_equal(nrow(download()$effects), 0L)
  expect_identical(seen, keys)
})

test_that("regEvidence fetches the original study and the self-regulation citations", {
  provenance <- list(query_source = "GPSAdb", direction = "upstream", padj = 0.05)
  input <- structure(data.frame(gene = "TP53", regulator = "TP53"), provenance = provenance)
  full <- input
  full$dataset <- "D21900"
  full$collectri <- "activation"
  full$log2fc <- -3
  full$padj <- 0.001
  full$evidence <- "supporting"
  full$metadata <- list(list(source = "GPSAdb", accession = "GSE68248"))
  local_mocked_bindings(genReg = function(...) full)
  withr::local_options(genekitr.reg_reference = NULL)
  local_mocked_bindings(curl_fetch_memory = function(url, handle) {
    if (grepl("eutils.ncbi.nlm.nih.gov", url, fixed = TRUE)) {
      expect_match(url, "id=200068248", fixed = TRUE)
      body <- '{"result":{"200068248":{"accession":"GSE68248","pubmedids":["27347849"]}}}'
    } else {
      expect_match(url, "&loops=1&sources=TP53&targets=TP53", fixed = TRUE)
      body <- paste("source_genesymbol\ttarget_genesymbol\treferences",
                    "TP53\tTP53\tCollecTRI:12164786",
                    "TP53\tJUN\tCollecTRI:15496412", sep = "\n")
    }
    list(status_code = 200L, content = charToRaw(body))
  }, .package = "curl")
  evidence <- regEvidence(input, "TP53", "TP53")
  expect_identical(evidence$pmid, c("27347849", "12164786"))
  expect_identical(evidence$dataset, c("D21900", NA_character_))
  expect_identical(evidence$source, c("GPSAdb", "CollecTRI"))
})
