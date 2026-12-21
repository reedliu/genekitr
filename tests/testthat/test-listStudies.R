test_that("study names resolve to established codes and expose ambiguity", {
  expect_identical(listStudies("lung")$study, c("LUAD", "LUSC"))
  expect_identical(studyCodes("lung adenocarcinoma"), "LUAD")
  expect_identical(studyCodes("luad_cptac_2020", "cptac"), "LUAD")
  expect_error(studyCodes("lung"), "LUAD|Lung Adenocarcinoma")
})
