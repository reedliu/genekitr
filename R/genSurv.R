#' Analyze overall survival by gene expression or another measurement
#'
#' @param id One human gene symbol for a TCGA RNA query.
#' @param study TCGA cancer name or code, such as \code{"LUAD"}. See \code{listStudies()}.
#' @param data Optional table with one row per independent patient.
#' @param value,time,event Column names for the measurement, follow-up time
#'   and event (0 censored, 1 event) when supplying \code{data}.
#'   Use \code{names(data)} to inspect the column names.
#' @param unit Follow-up time unit for supplied data. TCGA uses months.
#' @param cutoff Optional fixed cutoff on the measurement scale. The default
#'   uses the median of eligible patients. Values equal to the cutoff join
#'   the low group.
#' @return A list with group counts, the log-rank result, an unadjusted
#'   continuous Cox estimate per standard deviation, Kaplan-Meier fit,
#'   analyzed data and provenance.
#' @details The TCGA workflow matches unique profiled primary tumors to
#'   overall survival by patient ID. Patients with missing measurements
#'   or survival fields are excluded and counted. The cutoff is independent
#'   of survival outcomes. The Cox result summarizes an unadjusted association.
#'   The log-rank P value is missing when the observed follow-up provides no
#'   information to compare the groups.
#' @seealso \code{\link{plotSurv}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#gensurv}{Online function guide}
#' @examples
#' \donttest{
#' s <- genSurv("MKI67", study = "LUAD")
#' s$cox
#' plotSurv(s)
#' }
#' @export
genSurv <- function(id = NULL, study = "LUAD", data = NULL,
                    value = "expression", time = "time", event = "event",
                    unit = "months", cutoff = NULL) {
  endpoint <- "Survival"
  if (is.null(data)) {
    if (!is.character(id) || length(id) != 1L || is.na(id)) {
      stop("Supply one TCGA RNA gene symbol.", call. = FALSE)
    }
    data <- proTcgaRna(id, study)
    source <- attr(data, "provenance")
    value <- names(data)[3L]
    os <- proTcgaSurvival(source$study, data$patient)
    data$time <- os$time
    data$event <- os$event
    time <- "time"
    event <- "event"
    unit <- "months"
    endpoint <- "Overall survival"
  } else {
    if (!is.null(id)) stop("Choose either 'id' or 'data'.", call. = FALSE)
    source <- attr(data, "provenance") %||% list(source = "Provided data")
  }
  if (!all(lengths(list(value, time, event)) == 1L) || anyDuplicated(c(value, time, event))) {
    stop("Supply three distinct measurement, time and event columns.", call. = FALSE)
  }
  proNumericColumns(data, c(value, time, event))
  if (!is.character(unit) || length(unit) != 1L || is.na(unit) || !nzchar(trimws(unit))) {
    stop("Supply a follow-up time unit.", call. = FALSE)
  }
  if (any(!is.na(data[[time]]) & (!is.finite(data[[time]]) | data[[time]] < 0)) ||
      any(!is.na(data[[event]]) & !data[[event]] %in% c(0, 1))) {
    stop("Follow-up time must be nonnegative and event must be 0 or 1.", call. = FALSE)
  }
  measured <- is.finite(data[[value]]) & is.finite(data[[time]]) & !is.na(data[[event]])
  eligible <- data.frame(value = data[[value]][measured], time = data[[time]][measured],
                         event = data[[event]][measured])
  if ("patient" %in% names(data)) {
    eligible$patient <- as.character(data$patient[measured])
    if (anyNA(eligible$patient) || any(!nzchar(trimws(eligible$patient))) ||
        anyDuplicated(eligible$patient)) {
      stop("Analyzed patients must have unique and nonmissing patient IDs.", call. = FALSE)
    }
  }
  if (nrow(eligible) < 4L || !any(eligible$event == 1L & eligible$time > 0)) {
    stop("Survival analysis requires at least four patients and an observed event after time zero.",
         call. = FALSE)
  }
  split_method <- if (is.null(cutoff)) "median" else "fixed"
  if (is.null(cutoff)) cutoff <- stats::median(eligible$value)
  if (!is.numeric(cutoff) || is.complex(cutoff) || length(cutoff) != 1L || !is.finite(cutoff)) {
    stop("Supply a finite numeric cutoff.", call. = FALSE)
  }
  eligible$group <- factor(ifelse(eligible$value > cutoff, "High", "Low"), levels = c("Low", "High"))
  counts <- data.frame(group = levels(eligible$group), n = as.integer(table(eligible$group)),
                        events = as.integer(tapply(eligible$event, eligible$group, sum)))
  if (any(counts$n < 2L)) stop("The cutoff must leave at least two patients per group.", call. = FALSE)
  formula <- survival::Surv(time, event) ~ group
  fit <- survival::survfit(formula, data = eligible, conf.type = "log-log")
  test <- tryCatch(survival::survdiff(formula, data = eligible), error = function(e) {
    # Simultaneous events can leave zero variance for the group contrast.
    if (grepl("singular", conditionMessage(e), fixed = TRUE)) return(NULL)
    stop(e)
  })
  logrank <- if (!is.null(test) && all(test$exp > 0)) {
    stats::pchisq(test$chisq, df = 1L, lower.tail = FALSE)
  } else {
    NA_real_
  }
  eligible$z <- as.numeric(scale(eligible$value))
  model <- proCox(eligible)
  eligible$z <- NULL
  structure(list(summary = counts, logrank_p = logrank, cox = model, fit = fit,
                 data = eligible, cutoff = cutoff, split = split_method, measurement = value,
                 unit = unit, endpoint = endpoint, excluded = sum(!measured),
                 provenance = source), class = "genSurv")
}

proTcgaSurvival <- function(study, patients) {
  url <- paste0("https://www.cbioportal.org/api/studies/", study, "/clinical-data")
  rows <- contextJson(url, c(clinicalDataType = "PATIENT", pageSize = "100000"))
  fields <- c("patientId", "clinicalAttributeId", "value")
  if (!is.data.frame(rows) || !all(fields %in% names(rows)) || nrow(rows) >= 100000L) {
    stop("cBioPortal returned incomplete patient survival records.", call. = FALSE)
  }
  columns <- c("OS_MONTHS", "OS_STATUS")
  os <- rows[rows$clinicalAttributeId %in% columns, fields]
  if (!all(columns %in% os$clinicalAttributeId) ||
      anyNA(os[c("patientId", "clinicalAttributeId")]) ||
      anyDuplicated(os[c("patientId", "clinicalAttributeId")])) {
    stop("The selected study has no unambiguous overall survival data.", call. = FALSE)
  }
  followup <- os[os$clinicalAttributeId == "OS_MONTHS", ]
  status <- os[os$clinicalAttributeId == "OS_STATUS", ]
  time <- suppressWarnings(as.numeric(followup$value[match(patients, followup$patientId)]))
  event <- c(`0:LIVING` = 0L, `1:DECEASED` = 1L)[toupper(status$value[match(patients, status$patientId)])]
  data.frame(time = time, event = unname(event))
}

proCox <- function(data) {
  issue <- NULL
  fit <- tryCatch(withCallingHandlers(
    survival::coxph(survival::Surv(time, event) ~ z, data = data),
    warning = function(w) {
      issue <<- conditionMessage(w)
      invokeRestart("muffleWarning")
    }), error = function(e) {
      issue <<- conditionMessage(e)
      NULL
    })
  if (is.null(issue) && !is.null(fit)) {
    result <- summary(fit)
    hr <- result$conf.int[1L, c("exp(coef)", "lower .95", "upper .95")]
    if (all(is.finite(hr)) && all(hr > 0)) {
      return(data.frame(hr = hr[1L], lower = hr[2L], upper = hr[3L],
                        p = result$coefficients[1L, "Pr(>|z|)"], status = "ok", row.names = NULL))
    }
  }
  data.frame(hr = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_,
             status = issue %||% "Cox estimate unavailable")
}
