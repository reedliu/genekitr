test_that("mixed ID conversion preserves input and rejects ambiguous links", {
  v <- c("MONDO_0001056","ICD10CM:C16","EFO:0000305","MONDO:0000430","C16",NA,"ICD10CM:C16")
  z <- transDiseaseId(v)
  expect_identical(z$input_id,v)
  expect_equal(z$target_id,c("DOID:10534","DOID:10534","DOID:3459",NA,NA,NA,"DOID:10534"))
  expect_equal(z$status[4],"ambiguous")
  expect_error(transDiseaseId(v,"ICD"),"Specify")
  expect_equal(transDiseaseId("MeSH:D001943","MONDO")$target_id,"MONDO:0021100")
})

test_that("drug and disease filters agree on crosswalk IDs", {
  d <- data.frame(disease_id=c("MONDO_0001056","MONDO_0004989","MONDO_0007254", NA),
                  disease=c("gastric cancer","breast carcinoma","breast cancer","ICD10CM:C99"))
  expect_identical(disDiseaseIds("DOID:10534", d, d), d$disease_id[1])
  expect_equal(which(drugDiseaseMatch("ICD10CM:C16", d)),1)
  expect_equal(which(drugDiseaseMatch("EFO_0000305", d)),2)
  expect_false(any(drugDiseaseMatch("ICD10CM:C99", d)))
  expect_error(disDiseaseIds("ICD10CM:C99", d, d),"Unknown disease")
  expect_false(any(disMatchCode("MONDO:0000430", c("DOID:1","DOID:2"))))
})
