biosampleConditions <- function(condition) {
  if (is.null(condition)) return(NULL)
  choices <- c("normal", "adjacent", "tumor", "disease")
  if (!is.character(condition) || !length(condition) || !is.null(dim(condition)) ||
      anyNA(condition) || any(!tolower(trimws(condition)) %in% choices)) {
    stop("Choose 'normal', 'adjacent', 'tumor' or 'disease' for 'condition'.", call. = FALSE)
  }
  unique(tolower(trimws(condition)))
}

biosampleTumorCondition <- function(labels) {
  groups <- c("Primary Tumor" = "tumor", "Primary Solid Tumor" = "tumor",
              "Recurrent Tumor" = "tumor", "Recurrent Solid Tumor" = "tumor",
              "Metastatic" = "tumor", "Additional Metastatic" = "tumor",
              "Solid Tissue Normal" = "adjacent", "Normal Tissue" = "normal",
              "Untreated baseline" = "tumor", "Day 8 untreated" = "tumor",
              "Day 8 lenvatinib" = "tumor")
  unname(groups[labels])
}

biosampleConditionKeep <- function(labels, condition) {
  labels %in% condition | ("disease" %in% condition & labels %in% "tumor")
}

biosampleOrg <- function(species, org, default_species) {
  choices <- c("human", "mouse")
  if (is.null(org)) return(match.arg(species, choices))
  org <- match.arg(org, choices)
  if (!default_species && match.arg(species, choices) != org) {
    stop("Use the same value for 'org' and 'species'.", call. = FALSE)
  }
  org
}
