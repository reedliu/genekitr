test_that("canonical residue checks keep unresolved requests out of 3D", {
  loc <- list(value=1L,modifier="EXACT")
  f <- list(type="Natural variant",location=list(start=loc,end=loc),
    featureCrossReferences=list(list(database="dbSNP",id="rs1")),
    alternativeSequence=list(originalSequence="A",alternativeSequences=list("V","G")))
  x <- list(features=list(f),sequence="A",confidence=data.frame(position=1L,plddt=80),
            structure=data.frame(start=1,end=1,id="TEST"))
  v <- structureVariants(x,"rs1")
  expect_identical(v$change,c("A1V","A1G"))
  expect_equal(v$plddt,c(80,80))
  expect_identical(structureVariants(x,"p.A1V")$pdb_range,"TEST")
  expect_warning(y <- structureVariants(x,c("rs11","rs1")), "Unmapped")
  expect_true(is.na(y$plddt[1]))
  x$sequence <- "P"
  expect_true(all(structureVariants(x)$status=="reference_mismatch"))
  expect_true(all(is.na(structureVariants(x)$plddt)))
  x$features[[1]]$location$sequence <- "isoform2"
  expect_true(all(structureVariants(x)$status=="unsupported"))
  x$features <- list()
  expect_equal(nrow(structureVariants(x)),0)
})
