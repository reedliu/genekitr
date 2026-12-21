test_that("population filtering retains empty sets, IDs and member order", {
  sets <- list(a = c("b","a"), b = character(), c = c("d","a","c"))
  for (bg in list(c("a","a","b"),"x",NULL,letters))
    expect_identical(restrictPathways(sets,bg),lapply(sets,intersect,y=bg))
  expect_identical(restrictPathways(list(),letters),list())
})

test_that("indexed joins keep all candidate rows in original merge order", {
  ref <- data.frame(key=c("a","a","C","x","a","b"), token=c("a","a","c","x","a","b"),
                    source=letters[1:6])
  snapshot <- list(tables=list(hs=ref),indices=new.env(parent=emptyenv()))
  for (ids in list(c("b","a","c","a","z"),"a","z",character())) {
    rows <- seq_along(ids)
    old <- merge(data.frame(row=rows,token=ids),ref,by="token",sort=FALSE)
    found <- entrezLookup(snapshot,"hs",rows,ids)
    expect_identical(found[-1L],old[-1L])
  }
  expect_identical(ref,snapshot$tables$hs)
})

test_that("packed GO distances and partitioning respect cut boundaries", {
  z <- matrix(seq_len(64)/64,8)
  expect_equal(as.numeric(goDistances(z)),as.numeric(stats::as.dist(1-z)))
  g <- list(anc=list(c(1,5),c(2,5,6),c(3,6),4))
  ic <- list(ic=c(1,1,1,1,.5001,.5004),scale=1)
  expect_equal(unname(goResnikBlocks(g,1:4,ic,.5)),list(1:3))
  expect_length(goResnikBlocks(g,1:4,ic,.501),0)
})
