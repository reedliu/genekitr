#' Read registered trial results by NCT number
#'
#' @param nct One or more ClinicalTrials.gov identifiers.
#' @param endpoint Optional case-insensitive outcome title or keyword, such as
#'   \code{"remission"}. A keyword can match multiple outcomes. Compare the
#'   populations and time frames in \code{output = "choices"}. With one NCT ID,
#'   you can pass an \code{outcome_index} from that trial revision. Use the
#'   complete outcome title in scripts intended for later runs.
#' @param output Use \code{"results"} for outcome measurements or
#'   \code{"choices"} for posted outcome numbers, titles, types, populations
#'   and time frames. Both modes explain empty results in the console.
#' @return A data frame of outcome choices or posted measurements. Measurements
#'   include the original arm, outcome, time frame, units, denominator and any
#'   reported arm interval.
#'   \code{attr(x, "trials")} records trial status, result availability and
#'   source links. \code{attr(x, "comparisons")} holds reported between-arm
#'   estimates, confidence intervals and P values.
#' @details \code{percent} is populated for percentages and \code{n} records
#'   the reported participant denominator for that measurement. Other units
#'   remain in \code{unit} and \code{denominator_unit}. Saved trial results
#'   can be passed to \code{plotDrug()} after selecting one trial, population and
#'   time frame. Use the registry's own endpoint definitions to select rows.
#' @seealso \code{\link{genDrug}()}, \code{\link{plotDrug}()}\cr
#'   \href{https://reedliu.github.io/genekitr/variants.html#gentrial}{Online function guide}
#' @examples
#' \dontrun{
#' genTrial("NCT04996797", output = "choices")
#' genTrial("NCT04996797", endpoint = "remission", output = "choices")
#' # In the example registry revision, outcome 1 is clinical remission in cohort 1.
#' genTrial("NCT04996797", endpoint = 1L)
#' title <- "Percentage of Participants in Cohort 1 Achieving Clinical Remission"
#' x <- genTrial("NCT04996797", endpoint = title)
#' x[c("endpoint", "arm", "percent", "n")]
#' attr(x, "comparisons")
#' }
#' @export
genTrial <- function(nct, endpoint = NULL, output = c("results", "choices")) {
  output <- match.arg(output)
  nct <- unique(toupper(disInput(nct, "nct")))
  if (!all(grepl("^NCT[0-9]{8}$", nct)) || "NCT00000000" %in% nct) {
    stop("Supply NCT identifiers such as 'NCT04996797'.", call. = FALSE)
  }
  if (is.numeric(endpoint)) {
    if (length(nct) != 1L || !length(endpoint) || !is.null(dim(endpoint)) ||
        any(!is.finite(endpoint) | endpoint < 1 | endpoint != floor(endpoint))) {
      stop("Use positive outcome numbers with one NCT ID. Run genTrial(nct, output = 'choices').", call. = FALSE)
    }
  } else if (!is.null(endpoint)) endpoint <- disInput(endpoint, "endpoint")
  records <- lapply(nct, function(id) tryCatch(trialRecord(id), error = identity))
  trials <- Map(trialInfo, records, nct)
  data <- comparisons <- catalogs <- selected <- list()
  for (i in seq_along(records)) {
    record <- records[[i]]
    if (inherits(record, "error") || is.null(record)) next
    measures <- record$resultsSection$outcomeMeasuresModule$outcomeMeasures
    catalog <- dplyr::bind_rows(c(list(trialChoice()[0, ]), lapply(seq_along(measures), function(j) {
      trialChoice(nct[i], j, measures[[j]])
    })))
    catalogs[[i]] <- catalog
    kept <- trialChoiceRows(catalog, endpoint)
    if (length(measures) && !length(kept)) trials[[i]]$results <- "no_matching_endpoint"
    if (output == "choices") {
      selected[[i]] <- catalog[kept, , drop = FALSE]
      next
    }
    for (j in kept) {
      measure <- measures[[j]]
      data <- c(data, trialMeasurements(nct[i], j, measure))
      comparisons <- c(comparisons, lapply(measure$analyses, trialComparison,
                                          id = nct[i], index = j, measure = measure))
    }
  }
  trials <- dplyr::bind_rows(trials)
  if (any(trials$results == "source_unavailable")) {
    warning("ClinicalTrials.gov could not complete every lookup. See attr(x, 'trials').", call. = FALSE)
  }
  choices <- dplyr::bind_rows(c(list(trialChoice()[0, ]), catalogs))
  hint <- "Use genTrial(nct, output = 'choices') for outcome titles and numbers."
  for (state in c("trial_not_found", "not_posted", "no_posted_outcomes")) {
    ids <- trials$nct[trials$results == state]
    if (!length(ids)) next
    reason <- switch(state,
      trial_not_found = "Trial ID not found. Check the NCT number for ",
      not_posted = "Results have not been posted for ",
      no_posted_outcomes = "Results are posted without outcome tables for ")
    action <- if (state == "trial_not_found") "." else ". See attr(x, 'trials') for registry links."
    message(reason, toString(ids), action)
  }
  missed <- choices[choices$nct %in% trials$nct[trials$results == "no_matching_endpoint"], , drop = FALSE]
  if (nrow(missed)) {
    candidates <- if (is.character(endpoint)) unique(unlist(lapply(endpoint, choiceTitleSuggestions,
                                                                    labels = missed$endpoint)))
    index_note <- if (is.numeric(endpoint)) {
      paste0(" Outcome numbers range from 1 to ", max(missed$outcome_index), ".")
    }
    message("No posted endpoint matched in ", toString(unique(missed$nct)), ".",
            choiceExamples(candidates), index_note, " ", hint)
  }
  if (output == "choices") {
    out <- dplyr::bind_rows(c(list(trialChoice()[0, ]), selected))
    attr(out, "trials") <- trials
    return(out)
  }
  out <- dplyr::bind_rows(c(list(trialMeasurement()[0, ]), data))
  if (nrow(choices)) {
    report <- unique(out[c("nct", "outcome_index")])
    if (is.null(endpoint) && interactive()) message(hint)
    if (is.character(endpoint) && any(table(report$nct) > length(unique(endpoint)))) {
      matched <- choices[paste(choices$nct, choices$outcome_index) %in% paste(report$nct, report$outcome_index), ]
      message("The endpoint search matched several outcomes.",
              choiceExamples(paste0(matched$outcome_index, " = ", matched$endpoint)), " ", hint)
    }
  }
  attr(out, "trials") <- trials
  attr(out, "choices") <- choices
  attr(out, "comparisons") <- dplyr::bind_rows(c(list(trialComparison()[0, ]), comparisons))
  out
}

trialChoice <- function(nct = NA_character_, index = NA_integer_, measure = list()) {
  data.frame(nct = nct, outcome_index = index, endpoint = otTake(measure, "title"),
             outcome_type = otTake(measure, "type"), timepoint = otTake(measure, "timeFrame"),
             population = otTake(measure, "populationDescription"), unit = otTake(measure, "unitOfMeasure"))
}

trialChoiceRows <- function(catalog, endpoint) {
  if (is.null(endpoint)) return(seq_len(nrow(catalog)))
  if (is.numeric(endpoint)) return(which(catalog$outcome_index %in% endpoint))
  titles <- biosampleKey(catalog$endpoint)
  matched <- lapply(biosampleKey(endpoint), function(key) {
    exact <- which(titles %in% key)
    if (length(exact)) exact else which(grepl(key, titles, fixed = TRUE))
  })
  sort(unique(unlist(matched, use.names = FALSE)))
}

trialRecord <- function(id) {
  url <- paste0("https://clinicaltrials.gov/api/v2/studies/", id)
  for (attempt in seq_len(2L)) {
    response <- tryCatch(curl::curl_fetch_memory(url, curl::new_handle(
      connecttimeout = 5L, timeout = 15L, accept_encoding = "")), error = identity)
    if (!inherits(response, "error") && !response$status_code %in% c(408L, 500L, 502L, 503L, 504L)) break
  }
  if (inherits(response, "error")) stop(conditionMessage(response), call. = FALSE)
  if (response$status_code == 404L) return(NULL)
  if (response$status_code != 200L) stop("ClinicalTrials.gov returned HTTP ", response$status_code, ".", call. = FALSE)
  record <- jsonlite::fromJSON(rawToChar(response$content), simplifyVector = FALSE)
  if (!identical(record$protocolSection$identificationModule$nctId, id)) {
    stop("ClinicalTrials.gov returned an unexpected trial record.", call. = FALSE)
  }
  record
}

trialInfo <- function(record, id) {
  failed <- inherits(record, "error")
  problem <- if (failed) conditionMessage(record) else NA_character_
  if (failed) record <- NULL
  protocol <- record$protocolSection
  status <- protocol$statusModule
  measure_count <- length(record$resultsSection$outcomeMeasuresModule$outcomeMeasures)
  state <- if (failed) "source_unavailable" else if (is.null(record)) "trial_not_found" else if (
    measure_count) "posted" else if (isTRUE(record$hasResults)) "no_posted_outcomes" else "not_posted"
  result_refs <- Filter(function(ref) identical(ref$type, "RESULT"), protocol$referencesModule$references)
  data.frame(nct = id, title = otTake(protocol$identificationModule, "briefTitle"),
             phase = drugText(unlist(protocol$designModule$phases)),
             status = otTake(status, "overallStatus"), results = state,
             results_posted = otTake(status$resultsFirstPostDateStruct, "date"),
             registry_updated = otTake(status$lastUpdatePostDateStruct, "date"),
             result_pmid = drugText(unlist(lapply(result_refs, "[[", "pmid"))),
             source_url = paste0("https://clinicaltrials.gov/study/", id, "?tab=results"),
             retrieved = format(Sys.Date(), "%Y-%m-%d"), problem = problem)
}

trialMeasurements <- function(id, index, measure) {
  rows <- list()
  for (group in measure$classes) {
    for (category in group$categories) {
      denoms <- category$denoms %||% group$denoms %||% measure$denoms
      for (measurement in category$measurements) {
        rows[[length(rows) + 1L]] <- trialMeasurement(id, index, measure, group,
                                                       category, measurement, denoms)
      }
    }
  }
  rows
}

trialMeasurement <- function(id = NA_character_, index = NA_integer_, measure = list(),
                             group = list(), category = list(), measurement = list(),
                             denoms = list()) {
  arm_id <- otTake(measurement, "groupId")
  value_text <- otTake(measurement, "value")
  value <- trialNumber(value_text)
  unit <- otTake(measure, "unitOfMeasure")
  dispersion <- otTake(measure, "dispersionType")
  lower <- trialNumber(measurement$lowerLimit)
  upper <- trialNumber(measurement$upperLimit)
  counts <- lapply(denoms, function(denom) {
    hits <- Filter(function(x) identical(x$groupId, arm_id), denom$counts)
    if (length(hits) != 1L) return(NULL)
    data.frame(unit = otTake(denom, "units"), value = trialNumber(hits[[1L]]$value))
  })
  counts <- unique(dplyr::bind_rows(c(list(data.frame(unit = character(), value = numeric())), counts)))
  participants <- counts[counts$unit %in% c("Participants", "participants"), , drop = FALSE]
  chosen <- if (nrow(participants) == 1L) participants else counts
  arm <- Filter(function(x) identical(x$id, arm_id), measure$groups)
  data.frame(nct = id, outcome_index = index, endpoint = otTake(measure, "title"),
             outcome_type = otTake(measure, "type"), timepoint = otTake(measure, "timeFrame"),
             population = otTake(measure, "populationDescription"),
             class = otTake(group, "title"), category = otTake(category, "title"),
             arm_id = arm_id, arm = if (length(arm)) arm[[1L]]$title else arm_id,
             statistic = otTake(measure, "paramType"), unit = unit, value = value, value_text = value_text,
             percent = if (tolower(trimws(unit)) %in% c("percentage of participants", "percent of participants",
                                                       "percentage of patients", "percent of patients")) value else NA_real_,
             n = if (nrow(participants) == 1L) participants$value else NA_real_,
             denominator = if (nrow(chosen) == 1L) chosen$value else NA_real_,
             denominator_unit = if (nrow(chosen) == 1L) chosen$unit else NA_character_,
             dispersion = dispersion, spread = trialNumber(measurement$spread),
             lower = lower, upper = upper, confidence_level = trialConfidence(dispersion),
             comment = otTake(measurement, "comment"))
}

trialComparison <- function(analysis = list(), id = NA_character_, index = NA_integer_,
                            measure = list()) {
  data.frame(nct = id, outcome_index = index, endpoint = otTake(measure, "title"),
             timepoint = otTake(measure, "timeFrame"),
             arms = drugText(unlist(analysis$groupIds)),
             statistic = otTake(analysis, "paramType"), estimate = trialNumber(analysis$paramValue),
             lower = trialNumber(analysis$ciLowerLimit), upper = trialNumber(analysis$ciUpperLimit),
             confidence_level = trialNumber(analysis$ciPctValue), ci_sides = otTake(analysis, "ciNumSides"),
             p = otTake(analysis, "pValue"), method = otTake(analysis, "statisticalMethod"),
             comment = drugText(c(analysis$estimateComment, analysis$statisticalComment)))
}

trialNumber <- function(value) {
  if (is.null(value)) return(NA_real_)
  number <- suppressWarnings(as.numeric(value))
  if (is.finite(number)) number else NA_real_
}

trialConfidence <- function(dispersion) {
  if (is.na(dispersion) || !grepl("CONFIDENCE", dispersion, ignore.case = TRUE)) return(NA_real_)
  trialNumber(gsub("[^0-9.]", "", dispersion))
}
