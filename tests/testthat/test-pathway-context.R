pathwayContextFixture <- function() {
  gs <- list(geneset = data.frame(term = rep(c("Top", "Bottom"), each = 4L),
                                  gene = LETTERS[c(1:4, 9:12)]),
             geneset_name = NULL, organism = "custom", type = "custom")
  list(sets = gs, universe = LETTERS[1:12],
       ranks = stats::setNames(c(6:1, -1:-6), LETTERS[1:12]))
}

test_that("single and grouped ORA contexts keep contributor, input and background records", {
  data <- pathwayContextFixture()
  hits <- c("A", "B")
  fit <- genORA(hits, data$sets, universe = data$universe, min_gset_size = 2L,
                p_cutoff = 1, q_cutoff = 1)
  context <- genContext(fit, term_id = "Top")
  expect_identical(context$pathway_genes$gene_id, hits)
  expect_equal(context$pathway_results$background_size,
               length(intersect(data$universe, data$sets$geneset$gene)))
  expect_identical(context$pathway_results$p_value, fit$pvalue)
  expect_identical(subset(context$analysis_ids, role == "foreground")$input_id, hits)
  expect_equal(nrow(subset(context$analysis_ids, role == "background")), 2L)
  expect_length(context$genes$A$atlas, 0L)

  fit <- compareORA(list(first = hits, second = c("C", "I")),
                    universe = data$universe, geneset = data$sets, min_gset_size = 2L)
  context <- genContext(fit, term_id = "Top", group = "second")
  expect_identical(context$pathway_genes$gene_id, "C")
  expect_identical(context$pathway_results$overlap, 1L)
  expect_true(all(context$analysis_ids$group == "second"))
  non_hit <- genContext(fit, "B", term_id = "Top", group = "second")
  expect_false(non_hit$pathway_genes$contributes)
  expect_true(non_hit$pathway_genes$in_analysis)
  expect_error(genContext(fit, group = "second", gene_id = "C"), "Supply 'term_id'")
  expect_error(genContext(fit, "C"), "Supply 'term_id'")
})

test_that("single and prepared grouped GSEA contexts link original ranks and edges", {
  data <- pathwayContextFixture()
  fit <- genGSEA(data$ranks, data$sets, min_gset_size = 2L,
                 p_cutoff = 1, q_cutoff = NULL, set_seed = TRUE)
  context <- genContext(fit, term_id = "Top")
  edges <- strsplit(fit$gsea_df$core_enriched_geneID[fit$gsea_df$ID == "Top"], "/")[[1L]]
  expect_setequal(context$pathway_genes$gene_id, edges)
  expect_identical(context$pathway_genes$score, unname(data$ranks[context$pathway_genes$gene_id]))
  expect_true(all(context$analysis_ids$used))

  de <- data.frame(gene_id = rep(names(data$ranks), 2L),
                   group = rep(c("forward", "reverse"), each = length(data$ranks)),
                   stat = c(data$ranks, -data$ranks))
  rankings <- prepareGSEA(de, ranked_scope = "all_tested")
  fits <- compareGSEA(rankings, data$sets, min_gset_size = 2L)
  context <- genContext(fits, "A", term_id = "Top")
  expect_identical(context$pathway_genes$group, c("forward", "reverse"))
  expect_equal(context$pathway_genes$score, c(data$ranks[["A"]], -data$ranks[["A"]]))
  expect_equal(context$analysis_ids$input_row_id, c(1L, 13L))
  expect_equal(context$pathway_results$ranking_size, rep(length(data$ranks), 2L))

  filtered <- genGSEA(data$ranks, data$sets, min_gset_size = 2L, p_cutoff = 0,
                      set_seed = TRUE, on_empty = "return")
  expect_error(genContext(filtered, term_id = "Top"), "No contributing genes")
  trace <- genContext(filtered, "A", term_id = "Top")
  expect_true(is.na(trace$pathway_genes$contributes))
  expect_identical(trace$pathway_results$status, "tested_unreported")
})

test_that("source retry and Excel export preserve pathway evidence and analysis namespaces", {
  data <- pathwayContextFixture()
  entrez <- as.character(seq_along(data$universe))
  data$sets$geneset$gene <- entrez[match(data$sets$geneset$gene, data$universe)]
  # A frozen mapping keeps this test independent of the public annotation service.
  data$sets$organism <- "human"
  reference <- data.frame(input_id = entrez, entrezid = entrez, status = "direct",
                          symbol = data$universe)
  attr(reference, "organism") <- "human"
  attr(data$sets, "enrichment_reference") <- reference
  fit <- genORA(entrez[1:2], data$sets, universe = entrez, min_gset_size = 2L,
                p_cutoff = 1, q_cutoff = 1)
  recovered <- FALSE
  gtex_calls <- 0L
  local_mocked_bindings(
    transId = function(id, ...) {
      data.frame(input_id = id, symbol = reference$symbol[match(id, reference$entrezid)])
    },
    contextAtlas = function(gene_id, atlas, study) {
      gtex_calls <<- gtex_calls + 1L
      list(gene = gene_id, status = "available", dataset = "GTEx v8",
           url = "https://gtexportal.org/home/", data = data.frame(median_tpm = 1))
    },
    contextExpression = function(ids, atlas, ...) {
      lapply(ids, function(id) {
        if (!recovered) return(list(status = "unavailable", message = "Test outage"))
        list(status = "available", dataset = "BrainSpan", gene = id,
             url = "https://www.brainspan.org/", data = data.frame(expression = 2))
      })
    }
  )
  protein <- data.frame(gene = "A", sample = c("S1", "S2"), patient = c("P1", "P2"),
                        sample_type = "Primary", protein = c(2, 3), rna = c(5, NA))
  attr(protein, "provenance") <- list(study = "LUAD", protein_profile = "protein")
  context <- genContext(fit, term_id = "Top", atlas = c("gtex", "dev"), protein = protein)
  expect_identical(context$mapping$input_id, c("1", "2"))
  expect_identical(context$mapping$gene, c("A", "B"))
  expect_true(all(context$problems$source == "dev"))
  expect_equal(gtex_calls, 2L)
  recovered <- TRUE
  updated <- retryContext(context, "dev")
  expect_null(updated$problems)
  expect_equal(gtex_calls, 2L)
  expect_identical(updated$pathway_results, context$pathway_results)
  expect_identical(updated$analysis_ids, context$analysis_ids)
  expect_identical(updated$pathway_genes, context$pathway_genes)
  paired <- subset(updated$evidence, input_id == "1" & basis == "Same sample")
  expect_equal(paired$n, 1L)
  expect_equal(paired$total, 2L)
  expect_error(genContext(fit, term_id = "Top", atlas = "dev", org = "mouse"),
               "match the human or mouse organism")

  out <- tempfile(fileext = ".xlsx")
  on.exit(unlink(out), add = TRUE)
  exportXlsx(updated, filename = out)
  expect_true(all(c("pathway_genes", "pathway_results", "analysis_ids", "mapping",
                    "protein", "rna_gtex", "rna_dev", "source_details") %in% openxlsx::getSheetNames(out)))
  expect_equal(openxlsx::read.xlsx(out, sheet = "pathway_results")$p_value, fit$pvalue)
})
