test_that("priority separates coverage, conflicts, and unsupported genes", {
  local_mocked_bindings(releaseReference = function(resource) test_path("fixtures", "paired-geo-test.rds"))
  a <- genPrioritize(c("INHBA","GKN1","UAP1L1","INHBA","FAKEID"),"stomach")
  z <- a$summary[order(a$summary$input_row),]
  expect_equal(z$rank,c(1,1,2,1,NA))
  expect_equal(z$up,c(3,0,2,3,0))
  expect_identical(z$review[5],"Unresolved ID")
  expect_equal(length(a$samples),4L)
  d <- a$evidence
  d$logFC[d$study=="GSE66229"] <- -d$logFC[d$study=="GSE66229"]
  b <- prioritySummary(d,.05)$summary
  expect_true(all(is.na(b$rank)))
  expect_identical(b$review[1],"Conflicting")
  expect_error(prioritySummary(rbind(d,d),.05),"Repeated")
  expect_error(genPrioritize("INHBA","stomach",alpha=0),"alpha")
  expect_error(genPrioritize("INHBA"),"Choose")
  breast <- genPrioritize(c("ESR1","CD274","TP53"),"breast")
  expect_identical(breast$summary$review,c("One study","Insufficient coverage","No significant contrast"))
  expect_equal(breast$summary$available,c(2,1,2))
  expect_true(all(is.na(breast$summary$rank)))
  expect_equal(nrow(ggplot2::ggplot_build(plotPriority(breast))$data[[1]]),6)
  drop <- genPrioritize("UAP1L1","stomach",exclude="GSE66229")
  expect_identical(drop$summary$review,"One study")
  expect_identical(drop$excluded,"GSE66229")
})
