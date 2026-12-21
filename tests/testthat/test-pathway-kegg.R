test_that("KEGG input checks precede fetching", {
  m <- matrix(c(2,-2),2,dimnames=list(c("A","B"),"T"))
  expect_error(plotPathway(m,pathway="hsa00071/evil"),"organism-specific")
  expect_error(plotPathway(m,pathway="hsa00071",steps=data.frame()),"without steps")
  expect_error(plotPathway(m,layout="native"),"Supply a KEGG")
})

test_that("local KEGG steps preserve endpoints and genes", {
  skip_if_not_installed("xml2")
  d <- withr::local_tempdir()
  file <- file.path(d,"hsa99999.xml")
  m <- matrix(c(2,-2),2,dimnames=list(c("A","B"),"T"))
  expect_error(plotPathway(m,pathway="hsa99999",cache=d,offline=TRUE),"Offline")
  writeLines(c('<pathway name="path:hsa99999" org="hsa" title="Local">',
    '<entry id="2" type="gene" name="hsa:1 hsa:2"><graphics type="rectangle" x="10" y="10" width="18" height="8"/></entry>',
    '<reaction id="2" name="rn:R00001" type="reversible">',
    '<substrate name="cpd:C00001"/><substrate name="cpd:C00002"/><product name="cpd:C00003"/>',
    '</reaction></pathway>'),file)
  writeLines(c("ENTRY       hsa99999  Pathway","GENE        1  A; first","            2  B; second",
    "COMPOUND    C00001  S","            C00002  T","            C00003  U","///"),file.path(d,"hsa99999.txt"))
  run <- function(x) plotPathway(x,pathway="hsa99999",cache=d,offline=TRUE)
  p <- run(m)
  expect_equal(attr(p,"pathway")$rx$substrate,"S + T")
  expect_equal(attr(p,"pathway")$rx$direction,"reversible")
  expect_equal(attr(p,"plot_data")$value,c(2,-2))
  expect_silent(ggplot2::ggplot_build(p))
  expect_equal(attr(run(m[1,,drop=FALSE]),"plot_data")$value,c(2,NA_real_))
  rownames(m) <- c("hsa:1","2")
  expect_equal(attr(run(m),"plot_data")$value,c(2,-2))
  rownames(m) <- c("hsa:1","A")
  expect_error(run(m),"Multiple input")
  rownames(m) <- c("mmu:1","mmu:2")
  expect_error(run(m),"No matching")
  writeLines('<pathway name="path:hsa00001" org="hsa"/>',file)
  expect_error(run(m),"disagree")
})

test_that("nonadjacent reactions retain all enzymes and contrasts", {
  # The first enzyme set is used on rows 1 and 3 of a four-row map.
  nodes <- data.frame(node=rep(as.character(1:4),c(6,1,6,1)),
                      kegg=paste0("hsa:",c(1:6,7,1:6,8)))
  rx <- data.frame(node=as.character(1:4),reaction=paste0("R0000",1:4),
                   direction="irreversible",substrate_id="S",product_id="T",
                   substrate=paste(rep("Metabolite",5),collapse=""),product="T")
  nodes$gene <- LETTERS[match(nodes$kegg,unique(nodes$kegg))]
  map <- list(nodes=nodes,rx=rx,id="hsa99999")
  x <- matrix(seq_len(48),8,dimnames=list(LETTERS[1:8],letters[1:6]))
  d <- pathwayEffects(map,x,NULL,.05,FALSE)
  p <- pathwayReactions(map,d,c("blue","red"),"Test",NULL)
  rows <- attr(p,"reaction_rows")
  tiles <- attr(p,"reaction_tiles")
  expect_equal(rows$group,c(1,2,1,3))
  expect_true(all(is.finite(rows$y)))
  expect_equal(gsub("\n","",rows$left),rx$substrate)
  expect_equal(nrow(tiles),48)
  expect_equal(anyDuplicated(tiles[c("cx","cy")]),0L)
  expect_equal(tiles$value,x[cbind(match(tiles$gene,rownames(x)),match(tiles$contrast,colnames(x)))])
  expect_silent(ggplot2::ggplot_build(p))
})

test_that("KEGG native key enlarges repeated gene sets once without losing values", {
  skip_if_not_installed("png")
  n <- data.frame(node=rep(c("1","2"),each=10),kegg=paste0("hsa:",1:10),
                  gene=LETTERS[1:10],x=40,y=rep(c(20,50),each=10),width=46,height=17)
  map <- list(id="hsa99999",nodes=n)
  x <- matrix(seq_len(30),10,dimnames=list(LETTERS[1:10],c("b","a","c")))
  x[2,1] <- NA
  file <- tempfile(fileext=".png")
  png::writePNG(matrix(1,80,90),file)
  p <- pathwayNative(map,pathwayEffects(map,x,NULL,.05,TRUE),c("blue","red"),"Test",file)
  z <- attr(p,"node_tiles")
  key <- attr(p,"key_tiles")
  expect_equal(nrow(z),60)
  expect_equal(nrow(key),30)
  expect_equal(key$value,x[cbind(key$col,match(key$contrast,colnames(x)))])
  expect_equal(z$gene,LETTERS[z$col])
  expect_equal(anyDuplicated(key[c("cx","cy")]),0L)
  expect_silent(ggplot2::ggplot_build(p))
})
