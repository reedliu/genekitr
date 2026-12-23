test_that("unique conversion prefers a supported human symbol without displacing an old alias", {
  withr::local_options(list(genekitr.annotation_manifest_url = FALSE))
  skip_if_not("package:genekitr" %in% search())
  skip_if_not(exists("local_mocked_bindings", asNamespace("testthat"), inherits = FALSE))
  anno <- data.frame(
    symbol = c("GENEA", "OTHER", "OLD_B", "GENEB"),
    entrezid = c("101", "102", "103", "104"),
    ensembl = c("ENSG000001", "ENSG000002", NA, "ENSG000004"),
    hgnc_id = c("HGNC:101", "HGNC:102", NA, "HGNC:104"),
    chr = c(NA, "1", NA, "1"),
    summary = c(NA, "More information", NA, "Current gene")
  )
  index <- data.frame(symbol = c("GENEA", "GENEA", "OLD_B", "OLD_B"), rnum = 1:4)
  testthat::local_mocked_bindings(
    mapEnsOrg = function(...) "hsapiens",
    ensAnno = function(...) anno,
    gentype = function(...) "SYMBOL",
    getOrder = function(...) index,
    .package = "genekitr"
  )
  unique_result <- suppressMessages(transId(c("GENEA", "OLD_B"), "entrez", unique = TRUE))
  expect_identical(unique_result$entrezid, c("101", "104"))
  candidates <- suppressMessages(transId("GENEA", "entrez", unique = FALSE))
  expect_setequal(candidates$entrezid, c("101", "102"))
})

test_that("shared gene annotation preserves input rows and binds coordinates by Ensembl ID", {
  skip_if_not("package:genekitr" %in% search())
  skip_if_not(exists("local_mocked_bindings", asNamespace("testthat"), inherits = FALSE))
  root <- tempfile("genekitr-genes-")
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  ref <- file.path(root, "entrez-reference.tsv.gz")
  writeLines(c("organism\tkey\tentrezid\tkind\tsource\trecord",
               "hsapiens\tTP53\t7157\tsymbol\tHGNC\t11998",
               "hsapiens\t7157\t7157\tentrezid\tNCBI\t7157",
               "hsapiens\tENSG00000141510\t7157\tensembl\tNCBI\t7157",
               "hsapiens\tENSG00000141511\t7157\tensembl\tNCBI\t7157",
               "hsapiens\tP04637\t7157\tuniprot\tUniProtKB\tfixture"), ref)
  info <- file.path(root, "gene-info.tsv.gz")
  writeLines(c("organism\tentrezid\tensembl\tgene_name\tchr\tstart\tend\tstrand\tgene_biotype\tncbi_alias\tomim\thgnc_id\tsummary",
               "hsapiens\t7157\tENSG00000141510\ttumor protein p53\t17\t100\t200\t-1\tprotein_coding\tP53\t191170\tHGNC:11998\tA RefSeq summary without inline attribution.",
               "mmusculus\t22059\t\tfixture\t\t\t\t\t\t\t\t\t",
               "rnorvegicus\t24842\t\tfixture\t\t\t\t\t\t\t\t\t",
               "drerio\t30590\t\tfixture\t\t\t\t\t\t\t\t\t"), info)
  version <- list(date = "2026-12-01", version = "fixture", gene_info_sha256 = "fixture")
  testthat::local_mocked_bindings(
    sharedAnnotation = function(url, require_info = TRUE) {
      expect_match(url, "/genes/latest.json", fixed = TRUE)
      list(path = ref, release = version)
    },
    mapEnsOrg = function(...) "hsapiens",
    .package = "genekitr"
  )
  old <- options(genekitr.annotation_manifest_url = NULL,
                 genekitr.entrez_reference = NULL)
  on.exit(options(old), add = TRUE)

  ids <- c("ENSG00000141511.2", "P04637", "unknown", "ENSG00000141511.2")
  converted <- suppressMessages(transId(ids, keepNA = TRUE))
  expect_identical(converted$input_id, ids)
  expect_identical(converted$entrezid, c("7157", "7157", NA_character_, "7157"))
  genes <- suppressMessages(genInfo(ids))
  expect_identical(attr(genes, "annotation_version"), attr(converted, "annotation_version"))
  expect_identical(attr(genes, "mapping_audit"), attr(converted, "mapping_audit"))
  expect_named(genes, c("input_id", "symbol", "ensembl", "entrezid", "gene_name",
                        "gene_biotype", "chr", "start", "end", "strand"))
  full <- suppressMessages(genInfo("P04637", fields = "all"))
  expect_identical(unique(full$uniprot), "P04637")
  expect_true(all(c("ncbi_alias", "width") %in% names(full)))
  expect_identical(unique(full$summary), "A RefSeq summary without inline attribution.")
  annotated <- suppressMessages(transId(c("TP53", "unknown"), "symbol", keepNA = TRUE, addinfo = TRUE))
  expect_identical(annotated$summary, c(unique(full$summary), NA_character_))
  expect_identical(attr(annotated, "summary_source"), "shared Genekitr gene annotation")
  exact <- genes[genes$input_id == ids[1L], ]
  expect_identical(exact$ensembl, rep("ENSG00000141511", 2L))
  expect_true(all(is.na(exact$start)))
  all <- suppressMessages(transId("TP53", c("entrez", "ensembl")))
  expect_identical(all$entrezid, rep("7157", 2L))
  expect_setequal(all$ensembl, c("ENSG00000141510", "ENSG00000141511"))
  expect_equal(nrow(suppressMessages(transId("TP53", "ensembl", unique = TRUE))), 0L)
})

test_that("genInfo standardizes legacy fields and retains summaries on request", {
  skip_if_not("package:genekitr" %in% search())
  skip_if_not(exists("local_mocked_bindings", asNamespace("testthat"), inherits = FALSE))
  annotation <- data.frame(ensembl = "ENSG00000141510", symbol = "TP53", entrezid = "7157",
                           gc_content = "52", summary = "Functional summary from the reference")
  testthat::local_mocked_bindings(
    mapEnsOrg = function(...) "hsapiens",
    ensAnno = function(...) annotation,
    gentype = function(...) "ENSEMBL",
    getOrder = function(...) data.frame(ensembl = annotation$ensembl, rnum = 1L),
    .package = "genekitr"
  )

  queried <- genInfo(annotation$ensembl, hgVersion = "v19")
  expect_identical(queried$ensembl, annotation$ensembl)
  expect_identical(queried$gene_name, NA_character_)
  expect_identical(names(genInfo(hgVersion = "v19")), names(queried)[-1L])
  full <- genInfo(annotation$ensembl, hgVersion = "v19", fields = "all")
  expect_identical(full$summary, annotation$summary)
  expect_identical(full$gc_content, annotation$gc_content)
})

test_that("OrgDb supplements only missing targets and exposes unresolved ties", {
  withr::local_options(list(genekitr.annotation_manifest_url = FALSE))
  skip_if_not("package:genekitr" %in% search())
  skip_if_not(exists("local_mocked_bindings", asNamespace("testthat"), inherits = FALSE))
  calls <- list()
  testthat::local_mocked_bindings(
    mapEnsOrg = function(...) "hsapiens",
    ensAnno = function(...) data.frame(),
    gentype = function(id, ...) {
      if (!any(id %in% c("CURRENT", "GENE-beta", "ENSG000001"))) {
        stop("Wrong organism or input id has no match!")
      }
      if (all(grepl("^ENSG", id))) "ENSEMBL" else "SYMBOL"
    },
    legacyGenInfo = function(id, ...) {
      response_id <- sub("GENE-beta", "GENE-\u03b2", id, fixed = TRUE)
      targets <- c(CURRENT = "11", "GENE-beta" = "13", ENSG000001 = "12")
      data.frame(input_id = response_id, entrezid = unname(targets[id]))
    },
    orgDbEntrez = function(ids, org) {
      calls[[length(calls) + 1L]] <<- ids
      pairs <- data.frame(input_id = c("OLD", "TIE", "TIE"),
                          entrezid = c("20", "21", "22"), keytype = "ALIAS")
      list(candidates = pairs[pairs$input_id %in% ids, ],
           provenance = list(package = "org.Hs.eg.db", version = "test"))
    },
    .package = "genekitr"
  )
  ids <- c("CURRENT", "OLD", "TIE", "UNKNOWN", NA_character_, "ensg000001.2", "GENE-beta", "OLD")
  result <- suppressMessages(transId(ids, "entrez", unique = TRUE,
                                     keepNA = TRUE, fallback = "orgdb"))
  expect_identical(result$input_id, unique(ids))
  expect_identical(result$entrezid, c("11", "20", NA, NA, NA, "12", "13"))
  expect_identical(calls[[1]], c("OLD", "TIE", "UNKNOWN"))
  audit <- attr(result, "mapping_audit")
  expect_identical(audit$status$status,
                   c("genekitr", "orgdb", "ambiguous_orgdb", "unmatched",
                     "missing_input", "genekitr", "genekitr"))
  expect_false(any(audit$candidates$selected[audit$candidates$input_id == "TIE"]))
  expect_identical(audit$orgdb$version, "test")
  all <- suppressMessages(transId("TIE", "entrez", fallback = "orgdb"))
  expect_setequal(all$entrezid, c("21", "22"))
  expect_error(transId("OLD", "entrez"), "input id has no match")
  expect_error(transId("OLD", "ensembl", fallback = "orgdb"), "to Entrez only")
  expect_equal(nrow(transId(character(), "entrez", fallback = "orgdb")), 0L)
})

test_that("mouse conversion uses exact MGI spelling and retains conflicting evidence", {
  skip_if_not("package:genekitr" %in% search())
  skip_if_not(exists("local_mocked_bindings", asNamespace("testthat"), inherits = FALSE))
  reference <- tempfile(fileext = ".tsv")
  writeLines(c("key\tentrezid\tkind\tmgi_id",
               "Cpd\t11\tsymbol\tMGI:11", "CPD\t22\talias\tMGI:22",
               "Old\t22\tprevious\tMGI:22", "Shared\t11\talias\tMGI:11",
               "Shared\t22\talias\tMGI:22", "ENSMUSG000001\t22\tensembl\tMGI:22",
               "ENSMUSG000001\t11\tprevious\tMGI:11",
               "ENSMUSG000003\t22\tprevious\tMGI:22",
               "Partial\t11\talias\tMGI:11", "Partial\t\talias\tMGI:33"), reference)
  annotation <- data.frame(symbol = c("Cpd", "Homer2"),
                           entrezid = c("11", "22"),
                           ensembl = c("ENSMUSG000001", "ENSMUSG000002"))
  testthat::local_mocked_bindings(ensAnno = function(...) annotation,
                                  .package = "genekitr")
  ids <- c("Cpd", "CPD", "Old", "Shared", "ENSMUSG000001.3", "Partial", NA,
           "ensmusg000003.2", "CPD")
  result <- transId(ids, "entrez", org = "mouse", unique = TRUE, keepNA = TRUE,
                    mouse_reference = reference)
  expect_identical(result$input_id, ids)
  expect_identical(result$entrezid, c("11", "22", "22", NA, NA, NA, NA, "22", "22"))
  audit <- attr(result, "mapping_audit")
  expect_identical(audit$status$status, c("matched", "matched", "matched",
                   "ambiguous", "ambiguous", "missing_target", "missing_input", "matched", "matched"))
  expect_identical(audit$status$row, seq_along(ids))
  stable <- audit$candidates[audit$candidates$input_id == ids[5], ]
  expect_setequal(stable$source[stable$preferred], c("MGI", "Genekitr"))
  expect_false(any(stable$selected))
  expect_false(stable$preferred[stable$kind == "previous"])
  all <- transId("Shared", "entrez", org = "mouse", mouse_reference = reference)
  expect_setequal(all$entrezid, c("11", "22"))
})

test_that("frozen evidence uses the identifier namespace and retains exact conflicts", {
  skip_if_not("package:genekitr" %in% search())
  path <- tempfile(fileext = ".tsv")
  on.exit(unlink(path))
  reference <- data.frame(
    organism = "mmusculus",
    key = c("Cpd", "CPD", "Shared", "Shared", "ENSMUSG01", "ENSMUSG01",
            "ENSMUSG02", "ENSG02", "10", "NoTarget"),
    entrezid = c("10", "20", "20", "30", "10", NA, "20", "20", "10", NA),
    kind = c("symbol", "alias", "alias", "alias", "ensembl", "ensembl",
             "ensembl", "alias", "entrezid", "symbol"),
    source = c("MGI", "NCBI", "MGI", "NCBI", "NCBI", "MGI",
               "NCBI", "NCBI", "NCBI", "MGI"),
    record = as.character(seq_len(10L))
  )
  write.table(reference, path, sep = "\t", row.names = FALSE, na = "")
  ids <- c("Cpd", "CPD", "Shared", "ensmusg01.2", "ENSMUSG02", "ENSG02",
           "10", "NoTarget", NA, "CPD")
  x <- transId(ids, "entrez", org = "mouse", keepNA = TRUE,
               unique = TRUE, entrez_reference = path)
  expect_identical(x$input_id, ids)
  expect_identical(x$entrezid, c("10", "20", NA, "10", "20", NA, "10", NA, NA, "20"))
  audit <- attr(x, "mapping_audit")
  expect_identical(audit$status$status,
                   c("matched", "matched", "ambiguous", "matched", "matched",
                     "unmatched", "matched", "missing_target", "missing_input", "matched"))
  expect_true(anyNA(audit$candidates$entrezid))
  y <- transId("Shared", "entrez", org = "mouse", entrez_reference = path)
  expect_setequal(y$entrezid, c("20", "30"))
})

test_that("original Ensembl IDs distinguish renamed genes and retain conflicts", {
  skip_if_not("package:genekitr" %in% search())
  path <- tempfile(fileext = ".tsv")
  on.exit(unlink(path))
  reference <- data.frame(
    organism = "mmusculus",
    key = c("Old", "Current", "Current", "ENSMUSG01", "ENSMUSG02", "ENSMUSG02"),
    entrezid = c("20", "20", "30", "10", "20", "30"),
    kind = c("symbol", "symbol", "symbol", "ensembl", "ensembl", "ensembl"),
    source = c("MGI", "MGI", "NCBI", "NCBI", "NCBI", "NCBI"),
    record = as.character(seq_len(6L))
  )
  write.table(reference, path, sep = "\t", row.names = FALSE)
  ids <- c("Old", "Old", "Old", "Old", "Current", "Current", NA)
  anchor <- c("ensmusg01.4", "ENSMUSG02", "ENSMUSG99", "ENSG01", NA, "", "ENSMUSG01")
  fit <- transId(ids, "entrez", org = "mouse", unique = TRUE, keepNA = TRUE,
                 entrez_reference = path, ensembl_id = anchor, symbol_conflicts = "abstain")
  expect_identical(fit$input_id, ids)
  expect_identical(fit$entrezid, c("10", NA, NA, NA, NA, NA, "10"))
  audit <- attr(fit, "mapping_audit")
  expect_identical(audit$status$status, c("matched", "ambiguous", "unresolved_ensembl",
                                         "invalid_ensembl", "ambiguous", "ambiguous", "matched"))
  expect_identical(audit$status$symbol_check,
                   c("conflict", "partial_overlap", "unavailable", "unavailable", NA, NA, "unavailable"))
  expect_identical(audit$status$symbol_source_conflict,
                   c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE))
  preferred <- transId("Current", "entrez", org = "mouse", unique = TRUE,
                       entrez_reference = path)
  expect_identical(preferred$entrezid, "20")
  expect_true(attr(preferred, "mapping_audit")$status$symbol_source_conflict)
  expect_true(all(audit$candidates$lookup_role[audit$candidates$selected] == "ensembl_id"))
  expect_error(transId(ids, "entrez", org = "mouse", entrez_reference = path, ensembl_id = "ENSMUSG01"),
               "aligned")
  candidates <- transId("Old", "entrez", org = "mouse", entrez_reference = path,
                        ensembl_id = "ENSMUSG02")
  expect_setequal(candidates$entrezid, c("20", "30"))
})

test_that("nomenclature alias policy retains historical ties with stable ID precedence", {
  skip_if_not("package:genekitr" %in% search())
  path <- tempfile(fileext = ".tsv")
  on.exit(unlink(path))
  reference <- data.frame(
    organism = "hsapiens",
    key = c("Old", "Old", "Old", "Official", "Official", "ENSG01"),
    entrezid = c("10", "20", "30", "10", "20", "30"),
    kind = c("previous", "alias", "symbol", "symbol", "alias", "ensembl"),
    source = c("HGNC", "HGNC", "NCBI", "HGNC", "HGNC", "NCBI"),
    record = as.character(seq_len(6L))
  )
  write.table(reference, path, sep = "\t", row.names = FALSE)
  ids <- c("Old", "Official", "Old", "Absent")
  strict <- transId(ids, "entrez", entrez_reference = path,
                    ensembl_id = c(NA, NA, "ENSG01.3", NA), alias_policy = "nomenclature",
                    unique = TRUE, keepNA = TRUE)
  expect_identical(strict$entrezid, c(NA, "10", "30", NA))
  audit <- attr(strict, "mapping_audit")
  expect_identical(audit$status$status, c("ambiguous", "matched", "matched", "unmatched"))
  expect_identical(audit$alias_policy, "nomenclature")
  expect_true(any(audit$candidates$entrezid == "30" & audit$candidates$row == 1L &
                  !audit$candidates$selected))
  candidates <- transId("Old", "entrez", entrez_reference = path,
                        alias_policy = "nomenclature", unique = FALSE)
  expect_setequal(candidates$entrezid, c("10", "20"))
  expect_identical(transId("Old", "entrez", entrez_reference = path)$entrezid, "30")
  withr::local_options(list(genekitr.annotation_manifest_url = FALSE))
  expect_error(transId("Old", "entrez", alias_policy = "nomenclature"), "requires")
})

test_that("a changed Entrez reference is reloaded at the same path", {
  skip_if_not("package:genekitr" %in% search())
  path <- tempfile(fileext = ".tsv")
  on.exit(unlink(path))
  reference <- data.frame(organism = "hsapiens", key = "GeneA", entrezid = "10",
                          kind = "symbol", source = "HGNC", record = "HGNC:1")
  write.table(reference, path, sep = "\t", row.names = FALSE)
  first <- transId("GeneA", "entrez", entrez_reference = path)
  expect_identical(transId("GeneA", "entrez", entrez_reference = path), first)
  stamp <- file.info(path)$mtime
  reference$entrezid <- "20"
  write.table(reference, path, sep = "\t", row.names = FALSE)
  Sys.setFileTime(path, stamp)
  updated <- transId("GeneA", "entrez", entrez_reference = path)
  expect_identical(updated$entrezid, "20")
  expect_false(identical(attr(first, "mapping_audit")$reference_md5,
                         attr(updated, "mapping_audit")$reference_md5))
})

test_that("crosscheck abstains on conflicting exact names and honors original Ensembl IDs", {
  skip_if_not("package:genekitr" %in% search())
  path <- tempfile(fileext = ".tsv")
  on.exit(unlink(path))
  reference <- data.frame(
    organism = "hsapiens",
    key = c("AliasA", "ENSG01", "ENSG01", "AliasB", "ENSG02", "ENSG02", "ENSG02"),
    entrezid = c("10", "10", "20", "30", "30", "40", "50"),
    kind = c("alias", "ensembl", "ensembl", "previous", "ensembl", "ensembl", "ensembl"),
    source = c("HGNC", "HGNC", "NCBI", "HGNC", "HGNC", "NCBI", "NCBI"),
    record = c("HGNC:1", "HGNC:1", "20", "HGNC:2", "HGNC:2", "40", "50")
  )
  write.table(reference, path, sep = "\t", row.names = FALSE)
  input <- c("AliasA", "AliasA", "AliasB", "aliasa", "ENSG01")
  original <- c(NA, "ENSG01.2", NA, NA, NA)
  result <- transId(input, "entrez", entrez_reference = path, ensembl_id = original,
                    symbol_conflicts = "crosscheck", unique = TRUE, keepNA = TRUE)
  expect_identical(result$entrezid, c(NA, "20", "30", "10", "20"))
  audit <- attr(result, "mapping_audit")
  expect_identical(audit$status$status[1], "conflicting_cross_reference")
  expect_identical(audit$symbol_cross_reference_conflicts$ncbi_entrezid, "20")
  expect_identical(audit$status$symbol_check[2], "conflict")
  candidates <- transId("AliasA", "entrez", entrez_reference = path,
                        symbol_conflicts = "crosscheck")
  expect_identical(candidates$entrezid, "10")
  expect_identical(attr(candidates, "mapping_audit")$symbol_cross_reference_conflicts$ncbi_entrezid,
                   "20")
  dropped <- transId("AliasA", "entrez", entrez_reference = path,
                     symbol_conflicts = "crosscheck", unique = TRUE)
  expect_equal(nrow(dropped), 0L)
})

test_that("transId reports the version of the reference file actually used", {
  skip_if_not("package:genekitr" %in% search())
  reference <- tempfile(fileext = ".tsv")
  sidecar <- paste0(reference, ".version.tsv")
  on.exit(unlink(c(reference, sidecar)))
  writeLines(c("organism\tkey\tentrezid\tkind\tsource\trecord",
               "hsapiens\tGENE\t123\tsymbol\tHGNC\tHGNC:1"), reference)
  checksum <- unname(tools::md5sum(reference))
  writeLines(c("date\tversion\tmd5",
               paste("2026-12-01", "342d3b91bfb5", checksum, sep = "\t")), sidecar)
  expect_message(result <- transId("GENE", "entrez", entrez_reference = reference),
                 "dated 2026-12-01, version 342d3b91bfb5", fixed = TRUE)
  expect_identical(result$entrezid, "123")
  expect_identical(attr(result, "mapping_audit")$reference_version$date, "2026-12-01")

  writeLines(c("organism\tkey\tentrezid\tkind\tsource\trecord",
               "hsapiens\tGENE\t456\tsymbol\tHGNC\tHGNC:1"), reference)
  expect_message(result <- transId("GENE", "entrez", entrez_reference = reference),
                 "date unavailable", fixed = TRUE)
  expect_identical(result$entrezid, "456")
})

test_that("short transId calls use the configured Entrez reference", {
  skip_if_not("package:genekitr" %in% search())
  reference <- tempfile(fileext = ".tsv")
  pinned <- tempfile(fileext = ".tsv")
  saved <- options(genekitr.entrez_reference = reference)
  on.exit({
    options(saved)
    unlink(c(reference, pinned))
  })
  records <- c("organism\tkey\tentrezid\tkind\tsource\trecord",
               "hsapiens\tTP53\t7157\tsymbol\tHGNC\tHGNC:11998",
               "hsapiens\tENSG00000141510\t7157\tensembl\tNCBI\t7157",
               "mmusculus\tTrp53\t22059\tsymbol\tMGI\tMGI:98834")
  writeLines(records, reference)
  writeLines(sub("7157", "42", records, fixed = TRUE), pinned)

  mixed <- c("TP53", "ENSG00000141510.18")
  messages <- testthat::capture_messages(x <- transId(mixed))
  expect_match(messages[1L], "Loading the Genekitr Entrez reference", fixed = TRUE)
  expect_match(messages[2L], "Genekitr is using Entrez reference", fixed = TRUE)
  expect_false(any(grepl("Loading", testthat::capture_messages(transId(mixed)), fixed = TRUE)))
  expect_identical(x$entrezid, c("7157", "7157"))
  expect_identical(x, suppressMessages(transId(mixed, "entrez", entrez_reference = reference)))
  expect_identical(suppressMessages(transId("Trp53", org = "mouse"))$entrezid, "22059")
  expect_identical(suppressMessages(transId("TP53", entrez_reference = pinned))$entrezid, "42")
})
