test_that("genTrial preserves outcome values, denominators and reported CI", {
  endpoint <- list(title = "Clinical remission", timeFrame = "Week 12",
                   unitOfMeasure = "Percentage of participants",
                   groups = list(list(id = "A", title = "Study drug")),
                   denoms = list(list(units = "Participants", counts = list(list(groupId = "A", value = "68")))),
                   classes = list(list(categories = list(list(measurements = list(list(groupId = "A", value = "26.5")))))),
                   analyses = list(list(groupIds = list("A", "B"), paramType = "Risk Difference",
                                        paramValue = "25", ciLowerLimit = "11.8", ciUpperLimit = "36.5",
                                        ciPctValue = "95", pValue = "<.0001")))
  local_mocked_bindings(trialRecord = function(id) {
    if (id == "NCT99999999") return(NULL)
    posted <- id == "NCT04996797"
    list(protocolSection = list(identificationModule = list(nctId = id),
                                statusModule = list(overallStatus = if (posted) "COMPLETED" else "RECRUITING")),
         hasResults = posted,
         resultsSection = if (posted) list(outcomeMeasuresModule = list(outcomeMeasures = list(endpoint))))
  })
  x <- genTrial(c("nct04996797", "NCT06651281", "NCT99999999"), endpoint = "remission")
  expect_equal(x$percent, 26.5)
  expect_equal(x$n, 68)
  update <- attr(x, "trials")
  expect_identical(update$results, c("posted", "not_posted", "trial_not_found"))
  expect_identical(update$status[2L], "RECRUITING")
  contrasts <- attr(x, "comparisons")
  expect_equal(c(contrasts$estimate, contrasts$lower, contrasts$upper), c(25, 11.8, 36.5))
  expect_identical(contrasts$p, "<.0001")
  absent <- genTrial("NCT04996797", endpoint = "not an endpoint")
  expect_equal(nrow(absent), 0)
  expect_identical(attr(absent, "trials")$results, "no_matching_endpoint")
  expect_error(genTrial("NCT00000000"), "Supply NCT")
})

test_that("outcome catalog distinguishes a keyword from one registry index", {
  local_mocked_bindings(trialRecord = function(id) {
    list(hasResults = TRUE, resultsSection = list(outcomeMeasuresModule = list(
      outcomeMeasures = list(list(title = "Clinical remission", type = "PRIMARY"),
                             list(title = "Symptomatic remission", type = "SECONDARY")))))
  })
  options <- genTrial("NCT04996797", "remission", output = "choices")
  expect_identical(options$outcome_index, 1:2)
  expect_identical(genTrial("NCT04996797", 2L, output = "choices")$endpoint, "Symptomatic remission")
  expect_message(genTrial("NCT04996797", "clinical remision"), "Clinical remission")
  expect_message(out <- genTrial("NCT04996797", "clinical remision", output = "choices"),
                 "No posted endpoint matched.*Clinical remission")
  expect_identical(attr(out, "trials")$results, "no_matching_endpoint")
  expect_message(genTrial("NCT04996797", 999L, output = "choices"), "range from 1 to 2")
})

test_that("both trial views explain missing records and unpublished results", {
  local_mocked_bindings(trialRecord = function(id) {
    if (id == "NCT99999999") return(NULL)
    list(hasResults = FALSE)
  })
  for (mode in c("results", "choices")) {
    expect_message(x <- genTrial("NCT06651281", output = mode), "have not been posted")
    expect_identical(attr(x, "trials")$results, "not_posted")
    expect_message(x <- genTrial("NCT99999999", output = mode), "Trial ID not found")
    expect_identical(attr(x, "trials")$results, "trial_not_found")
  }
})
