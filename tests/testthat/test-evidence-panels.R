test_that("PCA matches groups by ID and rejects invalid input", {
  m <- matrix(log2(1:48), 12, dimnames=list(letters[1:12],LETTERS[1:4]))
  g <- c(D="B",A="A",B="B",C="A")
  p <- plotPanel(m,group=g)
  d <- attr(p,"plot_data")
  expect_identical(names(d$group),colnames(m))
  expect_equal(d$correlation,stats::cor(m))
  expect_equal(sum(d$variance),100)
  expect_error(plotPanel(m,group=g[1:3]),"Match")
  expect_error(plotPanel(m[,1:2]),"complete")
  m[1,1] <- NA
  expect_error(plotPanel(m),"complete")
})
test_that("ORA traces original inputs to the supplied effects", {
  a <- data.frame(geneID=c("1/2","2/3"),geneID_input=c("A/B","B/C"),
     Description=c("term A","term B"),Count=2,p.adjust=c(.01,.03))
  m <- matrix(1:6,3,dimnames=list(c("C","B","A"),c("one","two")))
  d <- attr(plotPanel(a,values=m),"plot_data")
  expect_equal(rownames(d$displayed)[1],"B")
  expect_equal(d$values["A",],m["A",])
  expect_true(all(d$displayed["B",]))
  expect_error(plotPanel(transform(a,Cluster=1:2),values=m),"one ORA")
  expect_error(plotPanel(a,values=m,top=0),"whole")
  rownames(m) <- letters[1:3]
  expect_error(plotPanel(a,values=m),"No ORA")
})
test_that("evidence panels reject absent inputs", {
  expect_error(plotPanel(NULL),"Supply")
  expect_error(plotPanel(list(protein=data.frame(accession="X"))),"coordinates")
  expect_error(plotPanel(structure(list(results=data.frame()),class="genekitr_gsea_result")),"term ID")
})

test_that("membership bundles preserve gene effects and missingness", {
  z <- data.frame(Description=c("first","second"),Count=c(3,2),
                  p.adjust=c(.02,.01),geneID=c("D/A/C","B/D"))
  m <- matrix(c(NA,1:7),4,dimnames=list(LETTERS[1:4],c("x","y")))
  p <- plotPanel(z,values=m,unit="log2 FC")
  d <- attr(p,"plot_data")
  expect_identical(d$values,m[rownames(d$displayed),,drop=FALSE])
  expect_identical(which(d$displayed["A",]),which(d$displayed["C",]))
  expect_equal(abs(diff(match(c("A","C"),rownames(d$displayed)))),1)
  expect_error(plotPanel(z,values=m*NA_real_),"finite")
  expect_error(plotPanel(z,values=m,unit=c("x","y")),"single unit")
  expect_silent(ggplot2::ggplot_build(p))
})

test_that("integrated structure requires a continuous segment", {
  x <- list(protein=data.frame(accession="X",length=10,gene="X"),
        confidence=data.frame(position=c(1,3,5),x=c(1,2,4),y=c(3,2,1),z=1,plddt=85),
        variants=data.frame(position=1,change="A1V",rsid="rs1",status="mapped"),
        domain=data.frame(start=1,end=5,id="IPR",name="Test"))
  expect_error(plotPanel(x),"consecutive")
  x$confidence$position[2] <- 2
  p <- plotPanel(x)
  expect_equal(attr(p,"plot_data")$variants$position,1)
  expect_silent(ggplot2::ggplot_build(p))
})
