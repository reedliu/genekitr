exprTop <- function(data, org = "human") {
  measurements <- intersect(c("tissue", "detected_fraction"), names(data))
  if (is.null(data$tissue)) data$tissue <- rep(NA_character_, nrow(data))
  if (is.null(data$detected_fraction)) data$detected_fraction <- rep(NA_real_, nrow(data))
  columns <- c("input_row", "input_id", "gene", "atlas", "group", "expression",
               "tissue", "detected_fraction")
  empty <- data[FALSE, columns, drop = FALSE]
  empty$rank <- empty$groups_measured <- empty$groups_at_half_peak <- integer()
  include <- data$atlas %in% c("gtex", "immune", "cell", "dice", "fetal")
  if (org == "mouse" && "sample_type" %in% names(data)) {
    include <- include | (data$atlas == "tumor" & data$sample_type %in% "Untreated baseline")
  }
  data <- data[include & is.finite(data$expression), columns]
  by_tissue <- ifelse(is.na(data$tissue), "", data$tissue)
  groups <- split(seq_len(nrow(data)), list(data$atlas, data$input_row, by_tissue), drop = TRUE)
  result <- lapply(groups, function(rows) {
    profile <- data[rows, , drop = FALSE]
    measured <- length(unique(profile$group))
    peak <- max(profile$expression)
    if (peak <= 0) {
      # Keep a row for a measured profile with no positive expression.
      top <- profile[1L, , drop = FALSE]
      top$group <- NA_character_
      top$detected_fraction <- NA_real_
      top$rank <- NA_integer_
      top$groups_at_half_peak <- 0L
    } else {
      ranks <- as.integer(rank(-profile$expression, ties.method = "min"))
      show <- which(ranks <= 3L & profile$expression > 0)
      show <- show[order(ranks[show], profile$group[show])]
      top <- profile[show, , drop = FALSE]
      top$rank <- ranks[show]
      top$groups_at_half_peak <- length(unique(profile$group[profile$expression >= peak / 2]))
    }
    top$groups_measured <- measured
    top
  })
  top <- dplyr::bind_rows(c(list(empty), result))
  columns <- setdiff(names(top), setdiff(c("tissue", "detected_fraction"), measurements))
  top[order(top$input_row, match(top$atlas, data$atlas)), columns, drop = FALSE]
}

exprSimpleContrast <- function(contrast) {
  columns <- c(gene = "gene", cancer = "cancer", tumor = "tumor_median",
               tcga_normal = "normal_median")
  if ("gtex_median" %in% names(contrast)) columns <- c(columns, gtex_normal = "gtex_median")
  out <- contrast[unname(columns)]
  names(out) <- names(columns)
  out
}

exprProfileTable <- function(data, providers, full = FALSE) {
  columns <- c("gene", "atlas", intersect("tissue", names(data)), "group")
  if (any(providers %in% c("dev", "mouse_dev"))) columns <- c(columns, "stage")
  context <- c("region_id", "cohort", "condition", "sample_type")
  if (full) context <- c(context, "region_acronym", "age_days")
  columns <- c(columns, intersect(context, names(data)), "expression",
               intersect("detected_fraction", names(data)))
  if (full) {
    columns <- c("input_id", columns)
    if (any(providers %in% c("tcga", "toil", "dev", "mouse_tumor", "mouse_dev", "mouse_immune"))) {
      columns <- c(columns, "q25", "q75", "n")
    }
    if (any(providers %in% c("tcga", "toil", "dev"))) columns <- c(columns, "donors")
  }
  if (!full && "dev" %in% providers) columns <- c(columns, "donors")
  data[columns]
}

exprResultTable <- function(data, multiple) {
  omit <- "input_row"
  if (!multiple) omit <- c(omit, "atlas")
  if (!any(data$input_id != data$gene, na.rm = TRUE)) omit <- c(omit, "input_id")
  data[setdiff(names(data), omit)]
}

exprLookupMessages <- function(status, missing_input) {
  failed <- unique(status[status$status == "unavailable", c("atlas", "message")])
  if (nrow(failed)) {
    failures <- paste(failed$atlas, failed$message, sep = " - ")
    message("Expression source unavailable. ", paste(failures, collapse = "\n"))
  }
  missing <- status[status$status == "not_found", , drop = FALSE]
  for (atlas in unique(missing$atlas)) {
    ids <- unique(missing$input_id[missing$atlas == atlas])
    extra <- if (length(ids) > 5L) paste0(" and ", length(ids) - 5L, " more") else ""
    message("No expression profile in ", atlas, " for ", toString(utils::head(ids, 5L)), extra, ".")
  }
  if (missing_input) message("Skipped ", missing_input, " missing or blank gene ID(s).")
}
