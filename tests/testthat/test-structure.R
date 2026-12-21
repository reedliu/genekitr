test_that("structure checks accession, species, missing data and PDB span", {
  refs <- list(list(database="PDB",id="8QH2",properties=list(list(key="Chains",value="A=58-507"))))
  expect_equal(structurePDB(refs,507)$start,58L)
  expect_true(is.na(structurePDB(refs,506)$end))
  expect_error(structureCA("ATOM      2  CA  MET A   1       1.336  11.469 -37.476  1.00 64.12           C","G"),"residues")
  expect_error(genStructure("Q3KQV9-2"),"primary")
  f <- function(url) if (grepl("uniprotkb",url))
    '{"primaryAccession":"Q3KQV9","organism":{"taxonId":9606},"sequence":{"value":"M"},"entryAudit":{"entryVersion":1}}' else ""
  expect_error(structureQuery("Q3KQV9",10090,f),"species")
  z <- structureQuery("Q3KQV9",9606,f)
  expect_equal(nrow(z$confidence),0L)
  expect_error(plotStructure(z,"3D"),"No compatible")
  expect_true(inherits(plotStructure(z),"ggplot"))
})
