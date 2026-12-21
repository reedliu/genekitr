test_that("a panel preserves the original leading edge, including negative ranks", {
  fit <- list(genelist = data.frame(id = letters[1:6], stat = c(3,2,1,-1,-2,-3)),
    geneset = data.frame(term = "neg", gene = c("e","f")), exponent = 1,
    gsea_df = data.frame(ID = "neg", NES = -2, p.adjust = .01, enrichmentScore = -1,
                         core_enriched_geneID = "f/e"))
  m <- matrix(1:12,6,dimnames = list(rev(letters[1:6]), c("A","B")))
  a <- plotGSEA(fit, heatmap = m)
  b <- plotGSEA(fit, heatmap = m, layout = "panel")
  expect_identical(attr(a,"plot_data"),attr(b,"plot_data"))
  expect_true(inherits(ggplot2::ggplotGrob(b), "gtable"))
  expect_error(plotGSEA(fit, layout = "panel"), "heatmap")
})
test_that("reaction anchors do not change cell order or missing values", {
  x <- matrix(c(1,2,NA,4),2,dimnames = list(c("Dld","Fh1"), c("A","B")))
  a <- plotPathway(x)
  b <- plotPathway(x, layout = "panel")
  expect_identical(attr(a,"plot_data"),attr(b,"plot_data"))
  expect_equal(sum(attr(b,"plot_data")$matched == "Dld",na.rm=TRUE),4)
  expect_true(inherits(ggplot2::ggplotGrob(b), "gtable"))
  expect_error(plotPathway(x,steps = data.frame(),layout = "panel"), "custom")
})
test_that("panel ORA uses the same foreground, including genes outside view", {
  de <- data.frame(gene=letters[1:3],logFC=c(-2,6,1),padj=c(.02,.03,.04))
  ora <- data.frame(Cluster=c("down","up"),Description=c("D","U"),
                    p.adjust=c(.01,.02),geneID_input=c("a","b"))
  a <- plotVolcano(de,enrich=ora,x_limit=4)
  b <- plotVolcano(de,enrich=ora,x_limit=4,layout="panel")
  expect_identical(attr(a,"plot_data"),attr(b,"plot_data"))
  expect_true(inherits(ggplot2::ggplotGrob(b), "gtable"))
  expect_error(plotVolcano(de,layout="panel"),"enrich")
  ora$p.adjust <- .8
  expect_true(inherits(ggplot2::ggplotGrob(plotVolcano(de,enrich=ora,layout="panel")), "gtable"))
})
