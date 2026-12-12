# Developmental ages as days after conception, for ordering stage labels.
devStageDays <- function(stage) {
  number <- suppressWarnings(as.numeric(sub("^([0-9.]+).*$", "\\1", stage)))
  unit <- sub("^[0-9.]+ *", "", stage)
  days <- ifelse(unit == "pcw", number * 7,
          ifelse(unit == "mos", 280 + number * 30.44,
          ifelse(unit == "yrs", 280 + number * 365.25, NA_real_)))
  mouse <- grepl("^[EP][0-9.]+$", stage)
  days[mouse] <- ifelse(substr(stage[mouse], 1L, 1L) == "E", 0, 19) +
    as.numeric(substring(stage[mouse], 2L))
  days
}
