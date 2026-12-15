enrichmentCollection <- function(pathways) {
  ids <- names(pathways)
  list(geneset = data.frame(term = rep(ids, lengths(pathways)),
                           gene = unlist(pathways, use.names = FALSE)),
       geneset_name = data.frame(term = ids, name = tolower(ids)),
       organism = "custom", type = "custom")
}

test_that("volcano coordinates disclose stored zeros and unavailable rows", {
  skip_if_not_installed("ggrepel")
  fit <- list(gsea_df = data.frame(ID = c("positive", "negative", "missing"),
                                  NES = c(2, -1, NA_real_), p.adjust = c(0, 0.04, NA_real_)))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  p <- plotGSEA(fit, "volcano", show_pathway = 1L)
  expect_identical(p$data$p.adjust, fit$gsea_df$p.adjust)
  expect_identical(p$data$stored_zero, c(TRUE, FALSE, FALSE))
  expect_gt(p$data$display_score[1L], p$data$display_score[2L])
  expect_equal(p$data$display_score[2L], -log10(0.04))
  expect_identical(p$data$display_label, c("positive", "negative", ""))
  expect_match(p$labels$caption, "1 row lacks")
})

test_that("genORA preserves the annotated background and hit-based adjustment family", {
  pathways <- list(Top = letters[1:4], Also = letters[3:6], Zero = letters[7:10],
                   Tiny = "a")
  sets <- enrichmentCollection(pathways)
  genes <- c("a", "b", "c", "outside")
  result <- genORA(genes, sets, universe = c(letters[1:10], "unannotated"),
                   min_gset_size = 2L, p_cutoff = 1, q_cutoff = 1)
  expected <- stats::phyper(c(2, 0), 4, 6, 3, lower.tail = FALSE)
  expect_identical(result$ID, c("Top", "Also"))
  expect_equal(result$Count, c(3L, 1L))
  expect_equal(result$pvalue, expected)
  expect_equal(result$p.adjust, stats::p.adjust(expected, "BH"))
  expect_equal(result$GeneRatio, c(1, 1 / 3))
  expect_equal(result$geneID, c("a/b/c", "c"))
  expect_identical(attr(result, "enrichment_provenance")$engine, "stats")
  expect_error(genORA("outside", sets), "No terms enriched")
  expect_error(genORA(genes, sets, universe = data.frame(gene = letters)),
               "vector of background gene IDs")
  args <- list(id = genes, geneset = sets, p_cutoff = 1, q_cutoff = 1,
               min_gset_size = 2L)
  labels <- c("A", "A", "B", "B")
  by_vector <- do.call(genORA, c(args, list(group_list = labels)))
  by_column <- do.call(genORA, c(args, list(group_list = data.frame(id = labels))))
  expect_identical(attr(by_column, "id_mapping"), attr(by_vector, "id_mapping"))
  expect_identical(by_column$Cluster, by_vector$Cluster)
})

test_that("genGSEA retains direct engine statistics and redraws from saved results", {
  genes <- letters[1:20]
  ranks <- stats::setNames(c(10:1, -1:-10), genes)
  pathways <- list(Bottom = tail(genes, 5L), Center = genes[8:13], Top = genes[1:5])
  sets <- enrichmentCollection(pathways)
  set.seed(1L, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  direct <- as.data.frame(fgsea::fgseaMultilevel(pathways, ranks, minSize = 2L, eps = 1e-10,
                                                BPPARAM = BiocParallel::SerialParam()))
  set.seed(79L)
  state <- .Random.seed
  fit <- genGSEA(ranks, sets, min_gset_size = 2L, p_cutoff = 1, q_cutoff = 1,
                 set_seed = TRUE)
  expect_identical(.Random.seed, state)
  stat <- attr(fit, "gsea_statistics")
  expect_identical(stat, direct[names(stat)])
  table <- fit$gsea_df
  index <- match(table$ID, direct$pathway)
  expect_true(all(mapply(setequal, strsplit(table$core_enriched_geneID, "/", fixed = TRUE),
                         direct$leadingEdge[index])))
  expect_identical(attr(fit, "enrichment_provenance")$engine, "fgsea")

  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit({grDevices::dev.off(); unlink(file)}, add = TRUE)
  expect_s3_class(invisible(plotGSEA(fit, plot_type = "fgsea", show_pathway = "Top")), "ggplot")
  expect_identical(.Random.seed, state)
  attr(fit, "gsea_statistics") <- NULL
  expect_s3_class(invisible(plotGSEA(fit, plot_type = "fgsea", show_pathway = table$ID[1L])),
                  "ggplot")
  expect_identical(.Random.seed, state)
})

test_that("genGSEA converts ranking names as genes and uses the member ID type", {
  ids <- c("MGC70870", "LOC93463", "MGC34796", "PTEN", "TP53", "MDM2", "BRCA1", "BRCA2")
  ranks <- stats::setNames(c(4:1, -1:-4), ids)
  entrez <- c("1", "2", "3", "5728", "7157", "4193", "672", "675")
  calls <- 0L
  local_mocked_bindings(
    gentype = function(...) stop("Legacy annotation unavailable"),
    transIdTerms = function(...) stop("Unexpected pathway ID detection"),
    convertGeneIds = function(id, transTo, org, ...) {
      calls <<- calls + 1L
      if (transTo == "symbol") {
        expect_identical(id, c("PTEN", "TP53"))
        return(data.frame(input_id = id, symbol = id))
      }
      expect_identical(id, ids)
      expect_identical(transTo, "entrezid")
      expect_identical(org, "hsapiens")
      data.frame(input_id = ids, entrezid = entrez)
    }
  )
  sets <- enrichmentCollection(list(Top = ids[1:3], Bottom = ids[6:8]))
  sets$organism <- "human (custom)"
  attr(sets, "annotation") <- list(organism = "human", id_type = "SYMBOL")
  run <- function(sets) genGSEA(ranks, sets, min_gset_size = 2L, p_cutoff = 1, q_cutoff = NULL,
                               set_seed = TRUE)
  direct <- run(sets)
  expect_identical(direct$genelist$ID, ids)
  expect_identical(calls, 1L)
  sets$geneset$gene <- entrez[match(sets$geneset$gene, ids)]
  attr(sets, "annotation")$id_type <- "NCBI Gene"
  converted <- run(sets)
  expect_identical(calls, 2L)
  expect_identical(converted$genelist$ID, entrez)
  expect_identical(attr(direct, "gsea_statistics"), attr(converted, "gsea_statistics"))
})

test_that("mixed enrichment inputs retain original rows and count each mapped gene once", {
  keys <- c("TP53", "P04637", "ENSG00000141510", "BRCA1", "unknown", "ambiguous")
  entrez <- c(rep("7157", 3L), "672", NA_character_, "22")
  local_mocked_bindings(
    convertGeneIds = function(...) {
      data.frame(input_id = c(keys, "ambiguous"), entrezid = c(entrez, "23"))
    },
    get_symbol = function(id, org) id
  )
  sets <- enrichmentCollection(list(Top = c("7157", "672", "23"), Other = c("24", "25")))
  sets$organism <- "human"
  attr(sets, "annotation") <- list(id_type = "NCBI Gene")
  ids <- c("TP53", "P04637", "ENSG00000141510", "672", "23", "24", "25", "unknown", "ambiguous")
  ranks <- stats::setNames(c(5:1, -1:-4), ids)
  fit <- genGSEA(ranks, sets, min_gset_size = 2, q_cutoff = NULL, p_cutoff = 1, set_seed = TRUE)
  expect_identical(fit$id_mapping$input_id, ids)
  expect_identical(fit$id_mapping$status[8:9], c("unmapped", "ambiguous"))
  expect_identical(fit$id_mapping$used[1:3], c(TRUE, FALSE, FALSE))
  expect_identical(fit$genelist$input_id[1L], "TP53")
  expect_match(fit$gsea_df$all_enriched_input_id[fit$gsea_df$ID == "Top"], "TP53")

  input <- c("TP53", "P04637", "672", "ENSG00000141510", "unknown", "ambiguous")
  ora <- genORA(input, sets, universe = c("P04637", "BRCA1", "23", "24", "25"),
                group_list = c("A", "A", "A", "B", "B", "B"),
                min_gset_size = 2, q_cutoff = 1, p_cutoff = 1)
  expect_equal(ora$Count, c(2L, 1L))
  expect_identical(ora$geneID_input, c("TP53/P04637/672", "ENSG00000141510"))
  audit <- attr(ora, "id_mapping")
  expect_identical(audit$input_id[audit$role == "foreground"], input)
  expect_identical(audit$status[audit$role == "foreground"][5:6], c("unmapped", "ambiguous"))
  expect_equal(sum(audit$used[audit$role == "background"]), 5L)
})

test_that("GO aliases resolve even when another input is a direct hit", {
  sets <- enrichmentCollection(list(DNA = c("TP53", "CDKN1A"), Control = c("BRCA1", "BRCA2")))
  sets$type <- "bp"
  sets$organism <- "human"
  attr(sets, "annotation") <- list(source = "go", id_type = "symbol")
  local_mocked_bindings(convertGeneIds = function(id, transTo, org, ...) {
    expect_identical(id, "P53")
    expect_identical(transTo, "symbol")
    data.frame(input_id = "P53", symbol = "TP53")
  })
  args <- list(geneset = sets, p_cutoff = 1, q_cutoff = 1, min_gset_size = 1L)
  fit <- do.call(genORA, c(list(id = c("BRCA1", "P53", "TP53")), args))
  expect_equal(fit$Count[fit$Description == "dna"], 1L)
  expect_identical(fit$geneID_input[fit$Description == "dna"], "P53/TP53")
  expect_identical(attr(fit, "id_mapping")$gene_id, c("BRCA1", "TP53", "TP53"))
})

test_that("legacy enrichment conversion looks up mixed namespaces separately", {
  annotation <- data.frame(symbol = c("TP53", "BRCA1", "EGFR"),
    ensembl = c("ENSG00000141510", "ENSG00000012048", "ENSG00000146648"),
    uniprot = c("P04637", "P38398", "P00533"), entrezid = c("7157", "672", "1956"))
  local_mocked_bindings(
    sharedAnnotationURL = function(...) NULL,
    speciesAnnotation = function(...) NULL,
    ensAnno = function(...) annotation,
    getOrder = function(org, keytype, ...) {
      out <- annotation[keytype]
      out$rnum <- seq_len(nrow(out))
      out
    }
  )
  context <- list(target = "entrezid", organism = "human", members = annotation$entrezid)
  ids <- c(" TP53 ", "ENSG00000012048.15", "p00533", "unknown", "7157")
  audit <- enrichmentMapIds(ids, context)
  expect_identical(audit$input_id, ids)
  expect_identical(audit$gene_id, c("7157", "672", "1956", NA_character_, "7157"))
  expect_identical(audit$status, c("mapped", "mapped", "mapped", "unmapped", "direct"))
})

test_that("GO output and saved rankings work in small GSEA plots offline", {
  skip_if_not_installed("cowplot")
  skip_if_not_installed("ggrepel")
  ranks <- stats::setNames(c(5:1, -1:-5), c("MGC70870", LETTERS[2:10]))
  sets <- enrichmentCollection(list("GO:0006915" = names(ranks)[1:3]))
  sets$type <- "bp"
  sets$organism <- "hsapiens"
  local_mocked_bindings(convertGeneIds = function(id, ...) data.frame(input_id = id, symbol = id))
  fit <- genGSEA(ranks, sets, min_gset_size = 2L, p_cutoff = 1, q_cutoff = NULL, set_seed = TRUE)
  expect_identical(names(fit$gsea_df)[1L], "ID")
  expect_identical(attr(fit$gsea_df, "go_ontology"), "bp")
  local_mocked_bindings(transId = function(...) stop("The plot tried to remap saved IDs"))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_s3_class(plotGSEA(fit, "classic", show_gene = "MGC70870"), "ggplot")
  expect_s3_class(plotGSEA(fit, "volcano"), "ggplot")
  expect_error(plotGSEA(fit, "ridge", show_pathway = "unknown"), "Choose a pathway")
  expect_equal(nrow(plotGSEA(fit, "bar", show_pathway = 1L)$data), 1L)
  names(fit$gsea_df)[1L] <- "Hs_BP_ID"
  expect_s3_class(plotGSEA(fit, "classic", label_by = "description"), "ggplot")

  observed <- calcScore(fit$geneset, ranks, "GO:0006915", 1)
  expected <- fgsea::calcGseaStat(ranks, 1:3, returnAllExtremes = TRUE)
  expect_equal(observed$runningScore[observed$position == 1L], unname(expected$tops))
})
