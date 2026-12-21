test_that("full sets and observed hits must both support a grouping", {
  sets <- list(A = letters[1:6], B = letters[1:5], C = letters,
               D = letters[1:5])
  tab <- data.frame(ID = names(sets), p.adjust = c(.02,.01,.03,.04),
                    geneID = c("a/b/c/d","a/b/c","a/b/c","a/b"))
  y <- simplifyEnrich(tab, geneset = sets)
  expect_identical(y$ID, c("B","C","D"))
  m <- attr(y,"enrich_map")
  expect_identical(m$extra_hits, c("d","","",""))
  expect_identical(m$representative_row, c(2L,2L,3L,4L))
  expect_equal(m$similarity[1], .75)
  expect_identical(m$p.adjust, tab$p.adjust)
  expect_equal(nrow(simplifyEnrich(tab, .8, sets)), 4)
  expect_error(simplifyEnrich(y),"original")
  expect_error(simplifyEnrich(tab),"membership")
  expect_error(simplifyEnrich(tab, geneset=sets[-1]),"membership")
  expect_error(simplifyEnrich(tab, geneset=within(sets, A <- "a")),"outside")
  expect_error(simplifyEnrich(tab, 0, sets),"threshold")
  expect_error(simplifyEnrich(rbind(tab,tab), geneset=sets),"unique")
  gmt <- tempfile(fileext=".gmt")
  on.exit(unlink(gmt))
  writeLines(vapply(names(sets),function(i) paste(c(i,"label",sets[[i]]),collapse="\t"),""),gmt)
  expect_identical(simplifyEnrich(tab, geneset=gmt)$ID, y$ID)
  writeLines("bad\trow",gmt)
  expect_error(simplifyEnrich(tab, geneset=gmt),"GMT")
})

test_that("sign, context and groups are protected even for identical hits", {
  paths <- list(A=letters, B=letters, C=letters, D=letters)
  tab <- data.frame(ID=names(paths), NES=c(1,1,-2,-1), p.adjust=.01,
                    core_enriched_geneID="a/b/c")
  fit <- list(gsea_df=tab,geneset=data.frame(term=rep(names(paths),each=26),gene=letters))
  short <- simplifyEnrich(fit)
  expect_identical(short$gsea_df$ID,c("A","C"))
  expect_identical(short$geneset,fit$geneset)
  expect_identical(attr(short,"enrich_map")$NES,tab$NES)
  tab$Description <- c("SET_UP","SET_DN","KEGG_MEDICUS_REFERENCE_X",
                       "KEGG_MEDICUS_PATHOGEN_SHIGELLA_X")
  expect_equal(nrow(simplifyEnrich(tab,geneset=paths)),4L)
  tab$Description <- NULL
  tab$Cluster <- rep(c("one","two"),2)
  expect_equal(nrow(simplifyEnrich(tab,geneset=paths)),4L)
  tab$NES[1] <- NA_real_
  expect_error(simplifyEnrich(tab,geneset=paths),"NES")
})

test_that("native ORA and GSEA retain membership and ranks", {
  genes <- letters[1:20]
  sets <- list(geneset=data.frame(term=rep(c("A","B","C"),each=5),
                                   gene=c(genes[1:5],genes[1:5],genes[16:20])),
               geneset_name=data.frame(term=c("A","B","C"),name=c("a","b","c")),
               type="custom",organism="custom")
  ora <- genORA(genes[1:4],sets,p_cutoff=1,q_cutoff=1,min_gset_size=2)
  y <- simplifyEnrich(ora)
  expect_identical(y$ID,"A")
  expect_identical(attr(y,"id_mapping"),attr(ora,"id_mapping"))
  expect_identical(attr(y,"enrichment_provenance"),attr(ora,"enrichment_provenance"))
  fit <- genGSEA(stats::setNames(c(10:1,-1:-10),genes),sets,p_cutoff=1,
                 q_cutoff=NULL,min_gset_size=2,set_seed=TRUE)
  short <- simplifyEnrich(fit)
  expect_equal(nrow(short$gsea_df),2L)
  expect_identical(short$genelist,fit$genelist)
  expect_identical(attr(short,"gsea_statistics"),attr(fit,"gsea_statistics"))
})

test_that("GO uses semantic grouping within NES sign", {
  skip_if_not_installed("GO.db")
  skip_if_not_installed("org.Hs.eg.db")
  x <- data.frame(ID=c("GO:0006955","GO:0006952"),p.adjust=c(.02,.03))
  z <- simplifyEnrich(x,org="human")
  expect_identical(z$ID,simplifyGO(x,org="human")$ID)
  x$NES <- c(-1,1)
  expect_identical(simplifyEnrich(x,.01,org="human")$ID,x$ID)
  x$ID[2] <- "other"
  expect_error(simplifyEnrich(x,org="human"),"Separate GO")
})
