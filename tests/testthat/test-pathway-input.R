test_that("plotPathway recognizes common differential expression columns", {
  de <- data.frame(log2FoldChange = c(1, -1), padj = c(.01, NA), row.names = c("HK2","GPI"))
  m <- matrix(c(1,-1), 2, dimnames = list(rownames(de), "log2FC"))
  q <- m
  q[,1] <- de$padj
  data <- function(...) attr(plotPathway(...), "plot_data")
  expect_identical(data(de), data(m, q))
  expect_identical(data(c(HK2 = 1, GPI = -1)), data(m))
  expect_identical(data(de, layout = "panel"), data(m, q, layout = "panel"))
  expect_identical(data(data.frame(gene = rownames(de), logFC = m[,1], adj.P.Val = q[,1])), data(m,q))
  expect_identical(data(data.frame(symbol = rownames(de), logFC = m[,1], FDR = q[,1])), data(m,q))
  expect_identical(data(data.frame(gene = rownames(de), avg_log2FC = m[,1], p_val_adj = q[,1])), data(m,q))
  expect_identical(data(data.frame(gene = rownames(de), logFC = m[,1], pvalue = 1e-8)), data(m))
})

test_that("long tables preserve comparison order and unmatched cells", {
  d <- data.frame(gene_id = c("HK2","GPI","HK2"), group = c("B","A","A"),
                  log2fc = c(1,-1,3), p_adjust = c(.01,.6,.2))
  z <- pathwayInput(d, TRUE)
  expect_equal(colnames(z$x), c("B","A"))
  expect_equal(as.vector(z$x), c(1,NA,3,-1))
  expect_equal(as.vector(z$padj), c(.01,NA,.2,.6))
  expect_identical(attr(plotPathway(d),"plot_data"), attr(plotPathway(z$x,z$padj),"plot_data"))
  expect_error(plotPathway(rbind(d,d), "mmu00071", offline = TRUE), "Duplicate")
  expect_error(plotPathway(transform(d, symbol = gene_id)), "one gene column")
  expect_error(plotPathway(transform(d, logFC = 2)), "one log2FC")
  expect_error(plotPathway(transform(d, padj = .02)), "one adjusted P")
  expect_error(plotPathway(transform(d, p_adjust = 2)), "adjusted P")
  expect_error(plotPathway(data.frame(log2FC = 2)), "gene column")
  expect_error(plotPathway(c(1,2)), "named log2FC")
  expect_error(plotPathway(d, "mmu00071", pathway = "mmu00010"), "only once")
  expect_error(plotPathway(d, "bad", offline = TRUE), "organism-specific")
  expect_error(plotPathway(d, "hsa99999", cache = tempdir(), offline = TRUE), "Offline")
})

test_that("a selected gene list gets guidance to the ORA input check", {
  expect_error(checkEnrich(c("a", "b")), "use method = 'ORA'", fixed = TRUE)
})
