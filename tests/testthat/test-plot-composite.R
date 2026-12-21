test_that("the linked leading edge uses ranks, not labels or input order", {
  gl <- data.frame(id = letters[1:6], stat = c(3, 2, 1, -1, -2, -3))
  fit <- list(genelist = gl, exponent = 1,
    geneset = data.frame(term = rep(c("pos","neg"), each = 2), gene = c("a","b","e","f")),
    gsea_df = data.frame(ID = c("pos","neg"), NES = c(2,-2), p.adjust = .01,
                         enrichmentScore = c(1,-1), core_enriched_geneID = c("a/b","f/e")))
  m <- matrix(1:12, 6, dimnames = list(rev(gl$id), c("S1","S2")))
  p <- plotGSEA(fit, heatmap = m, labels = c(a = "Alpha"))
  expect_true(inherits(p, "patchwork"))
  x <- attr(p, "plot_data")
  expect_identical(x$displayed$label, c("Alpha","b"))
  expect_equal(x$tiles$value, c(6,5,12,11))
  expect_equal(x$hits$x, 1:2)
  p <- plotGSEA(fit, heatmap = m, show_pathway = "neg", top = 1)
  expect_identical(attr(p, "plot_data")$displayed$gene, "f")
  p <- plotGSEA(fit, heatmap = m[-1, ], show_pathway = "neg")
  expect_identical(attr(p, "plot_data")$leading$measured, c(TRUE,FALSE))
  expect_error(plotGSEA(fit, heatmap = m, top = 0), "whole")
  expect_error(plotGSEA(fit, heatmap = m[1:3, ]), "No leading")
  expect_error(plotGSEA(fit, heatmap = m, show_pathway = c("pos","neg")), "one")
  fit$gsea_df$core_enriched_geneID[1] <- "a"
  expect_error(plotGSEA(fit, heatmap = m), "leading edge")
  fit$genelist <- NULL
  expect_error(plotGSEA(fit, heatmap = m), "sorted ranks")
})

test_that("enzyme steps align by gene and contrast, including missing values", {
  m <- matrix(1:6, 3, dimnames = list(c("Gpi1","Pcx","Fh1"),c("A","B")))
  z <- m / 100
  z[2,1] <- NA
  p <- plotPathway(m, z[3:1,2:1])
  d <- attr(p, "plot_data")
  expect_true(inherits(p, "ggplot"))
  expect_equal(d$value[!is.na(d$value)], 1:6)
  expect_equal(d$padj[!is.na(d$value)], as.vector(z))
  expect_equal(sum(d$significant), 3)
  expect_true(all(is.na(d$value[d$gene == "HK1"])))
  expect_error(plotPathway(m, z[,1,drop = FALSE]), "matching names")
  expect_error(plotPathway(m, z*100), "adjusted P")
  steps <- data.frame(gene = "Pcx", pathway = "Test", from = "A", to = "B")
  expect_equal(nrow(attr(plotPathway(m, steps = steps), "plot_data")), 2)
  expect_error(plotPathway(m, steps = rbind(steps, steps)), "unique")
  rownames(m)[2] <- "GPI1"
  expect_error(plotPathway(m), "unique")
})

test_that("linked volcano distinguishes thresholds, missing values and swapped ORA", {
  de <- data.frame(gene = letters[1:6], logFC = c(4,-2,1,2,0,NA),
                   padj = c(.02,0,.02,.05,.9,.01))
  ora <- data.frame(Cluster = c("up","down"), Description = c("U","D"),
                    geneID_input = c("a","b"), p.adjust = c(.01,.05))
  p <- plotVolcano(de, enrich = ora, x_limit = 3)
  x <- attr(p,"plot_data")
  expect_true(inherits(p, "patchwork"))
  expect_equal(nrow(x$points), 5)
  expect_equal(sum(x$points$side == "other"), 3)
  expect_equal(x$points$gene[x$points$outside], "a")
  expect_true(all(is.finite(x$points$height)))
  expect_equal(x$up$Description, "U")
  expect_null(x$down)
  expect_error(plotVolcano(de, enrich = list(down = ora[1, ])), "thresholds")
  expect_error(plotVolcano(rbind(de, de[1, ]), enrich = ora), "one complete")
  expect_error(plotVolcano(de, enrich = ora, x_limit = .5), "x_limit")
  expect_null(attr(plotVolcano(de, enrich = ora, stat_cutoff = .005),"plot_data")$up)
  expect_true(inherits(plotVolcano(de[1:5, ], enrich = list(up = ora[1, ])), "patchwork"))
})
