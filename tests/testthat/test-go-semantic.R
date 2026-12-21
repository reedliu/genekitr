test_that("GO groups respect ties and the minimum pairwise similarity", {
  m <- matrix(c(1,.8,.2,.8,1,.6,.2,.6,1),3)
  expect_equal(goReduce(m,c(2,2,1),.5),c(2,2,3))
  expect_equal(goReduce(m,c(2,3,1),.9),1:3)
  expect_equal(goReduce(matrix(1),2,.3),1L)
  expect_error(simplifyGO(NULL,threshold=2),"threshold")
  expect_error(simplifyGO(data.frame(ID="TP53",p.adjust=.01)),"GO identifier")
})

test_that("maximum contribution is used across unequal paths in a DAG", {
  g <- list(id=letters[1:4],anc=list(1L,2:1,3:1,4:1),
    links=data.frame(child=c(2,3,3,4,4),parent=c(1,1,2,2,3),w=c(.8,.6,.8,.6,.8)),
    parent=list(integer(),1L,2:3,4:5))
  expect_equal(goWang(g,c(1,4))[1,2],(1+.512)/(1+1+.8+.64+.512))
})

test_that("GO simplification separates groups and keeps unknown IDs", {
  skip_if_not_installed("GO.db")
  skip_if_not_installed("RSQLite")
  x <- data.frame(ID=c("GO:0008150","GO:0008150","GO:0009987","GO:0009987",
                        "GO:0003674","GO:0005575","GO:9999999"),
                  Cluster=c("A","B","A","B","A","A","A"),p.adjust=c(0,.2,.1,.01,.01,.04,.03))
  expect_warning(y <- simGO(x,"Wang",threshold=0),"retained")
  expect_equal(y$ID,x$ID[c(1,4,5,6,7)])
  z <- attr(y,"go_map")
  expect_equal(z$parent,x$ID[c(1,4,1,4,5,6,7)])
  expect_identical(z$status[7],"unknown")
  expect_error(simplifyGO(x,"Wang",ont="MF"),"disagree")
  expect_error(simplifyGO(rbind(x,x),"Wang"),"unique")
  expect_error(simplifyGO(x[1,]),"org")
  expect_equal(simGO(x[1,],"Wang")$ID,x$ID[1])
  expect_warning(u <- simplifyGO(x[7,],"Wang"),"retained")
  expect_equal(u$ID,x$ID[7])
})

test_that("information content uses organism metadata or explicit names", {
  skip_if_not_installed("GO.db")
  skip_if_not_installed("RSQLite")
  skip_if_not_installed("org.Hs.eg.db")
  x <- data.frame(ID=c("GO:0006955","GO:0002376"),qvalue=c(.01,NA),p.adjust=c(.04,.05))
  attr(x,"go_organism") <- "hsapiens"
  for(method in c("Resnik","Rel","Jiang","Lin")) {
    y <- simplifyGO(x,method)
    expect_identical(y,simplifyGO(x,method,org="human",ont="BP"))
    expect_equal(attr(y,"go_settings")$organism_db,"org.Hs.eg.db")
    expect_true(all(is.finite(attr(y,"go_map")$similarity)))
  }
})
