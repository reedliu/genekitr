test_that("genBind reports peaks, unavailable biosamples and absent target rows", {
  local_mocked_bindings(bindAtlas = function(assembly, regulator) {
    expect_identical(assembly, "mm10")
    expect_identical(regulator, "Yy1")
    list(
      lines = c("Target_genes\tYy1|Average\tSRX1|C2C12\tDRX2|C2C12\tERX3|Muscle_satellite_cells\tSTRING",
                "Tcf4\t20\t60\t0\t0\t", "Id4\t25\t0\t0\t75\t"),
      provenance = list(assembly = assembly)
    )
  })
  summary <- genBind("Yy1", c("TCF4", "Id4", "Unlisted"),
                     cell = c("C2C12", "Skeletal muscle"), species = "mouse")
  expect_identical(summary$target, rep(c("Tcf4", "Id4", "Unlisted"), each = 2L))
  expect_identical(summary$experiments, c(2L, 0L, 2L, 0L, NA_integer_, NA_integer_))
  expect_identical(summary$with_peak, c(1L, 0L, 0L, 0L, NA_integer_, NA_integer_))
  expect_identical(summary$status, c("peak_reported", "no_experiments", "no_peak_reported",
                                     "no_experiments", "target_not_listed", "target_not_listed"))
  detail <- genBind("Yy1", "Id4", "Muscle satellite cells", "mouse", "full")
  expect_identical(detail$accession, "ERX3")
  expect_identical(detail$score, 75)
  expect_identical(attr(detail, "provenance")$assembly, "mm10")
  expect_equal(nrow(genBind("Yy1", "Id4", "Unknown cell", "mouse", "full")), 0L)
  expect_error(genBind("../Yy1", "Id4"), "gene symbols")
})
