#' Compare RNA across variant or copy-number groups
#'
#' @param x Sample table from `genMut()` with one variant gene and RNA.
#' @param expr RNA gene to compare. Defaults to the only RNA column.
#' @param group Use `"consequence"` (requires `classify = TRUE`),
#'   `"status"` for pooled mutations, or a copy-number column such as
#'   `"cna_ERBB2"`. Use `names(x)` to see the columns in the sample table.
#' @param boot Bootstrap resamples for the 95 percent interval. Use
#'   `set.seed()` to reproduce it.
#' @return A data frame with sample type, group, patient count, median,
#'   median difference versus reference, and interval limits. The
#'   `audit` attribute records exclusions by sample type (missingness
#'   counts can overlap) and the `data`
#'   attribute contains the analyzed observations.
#' @details Expression uses log2(batch-normalized RSEM + 1). Comparisons
#'   use one observation per patient within each sample type. The reference
#'   is profiled patients without a reported variant, or the neutral GISTIC
#'   group for copy-number comparisons. Percentile intervals resample
#'   patients independently in each group and require 10 patients in both
#'   groups. The `influence` attribute records the range of differences
#'   after dropping each patient in groups of size 2 to 9 against the
#'   original reference. Results describe cohort associations.
#' @seealso `plotMut()`, `genMut()`\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#genmuteffect}{Online function guide}
#' @examples
#' \donttest{
#' x <- genMut("JAK1", expr = "CD274", classify = TRUE)
#' d <- genMutEffect(x)
#' d
#' plotMut(d)
#' }
#' @export
genMutEffect <- function(x, expr = NULL, group = "consequence", boot = 1000L) {
  keys <- c("gene", "sample", "patient", "sample_type", "status")
  if (!is.data.frame(x) || !nrow(x) || !all(keys %in% names(x)) || length(unique(x$gene)) != 1L) {
    stop("Supply a sample table from genMut() for one variant gene.", call. = FALSE)
  }
  groups <- grep("^(consequence|status|cna_.+)$", names(x), value = TRUE)
  if (!is.character(group) || length(group) != 1L || is.na(group) || !group %in% groups) {
    stop("Choose a 'group' column from the sample table.", choiceExamples(groups),
         " Use classify = TRUE in genMut() to add 'consequence'.", call. = FALSE)
  }
  if (!is.numeric(boot) || is.complex(boot) || length(boot) != 1L || !is.finite(boot) ||
      boot < 100 || boot > .Machine$integer.max || boot %% 1 != 0) {
    stop("'boot' must be a whole number of at least 100.", call. = FALSE)
  }
  expr <- mutRnaGene(x, expr)
  rna <- x[[paste0("expression_", expr)]]
  proNumericColumns(x, paste0("expression_", expr))
  if (any(is.finite(rna) & rna < 0)) stop("RNA values must be nonnegative RSEM.", call. = FALSE)
  copy_number <- startsWith(group, "cna_")
  labels <- mutEffectLabels(group)
  reference <- names(labels)[1L]
  calls <- as.character(x[[group]])
  known <- !is.na(calls) & calls %in% names(labels)
  profiled <- x$status %in% c("no_mutation_reported", "mutation_reported")
  type <- as.character(x$sample_type)
  type[is.na(type) | !nzchar(trimws(type))] <- "Sample type unavailable"
  keep <- known & is.finite(rna) & (copy_number | profiled) & type != "Sample type unavailable"
  audit <- data.frame(sample_type = type, samples = 1L, included = as.integer(keep),
                      excluded = as.integer(!keep),
                      missing_group = as.integer(!known), missing_rna = as.integer(!is.finite(rna)))
  audit <- stats::aggregate(audit[-1L], audit[1L], sum)
  observations <- data.frame(x[keep, c("sample", "patient")], sample_type = type[keep],
                             group = factor(calls[keep], levels = names(labels)),
                             value = log1p(rna[keep]) / log(2))
  for (key in c("sample", "patient")) {
    ids <- observations[[key]]
    if (anyNA(ids) || any(!nzchar(trimws(ids))) ||
        anyDuplicated(observations[c("sample_type", key)])) {
      stop("Supply unique and nonmissing ", key, " IDs within each sample type.", call. = FALSE)
    }
  }
  if (!nrow(observations)) stop("No samples have both a group and RNA measurements.", call. = FALSE)
  splits <- split(observations, observations$sample_type)
  rows <- lapply(splits, function(d) {
    values <- split(d$value, d$group, drop = TRUE)
    baseline <- values[[reference]]
    do.call(rbind, lapply(names(values), function(label) {
      z <- values[[label]]
      center <- stats::median(z)
      difference <- if (length(baseline)) center - stats::median(baseline) else NA_real_
      interval <- c(NA_real_, NA_real_)
      influence <- c(NA_real_, NA_real_)
      if (label != reference && length(baseline)) {
        if (length(z) >= 10L && length(baseline) >= 10L) {
          draws <- replicate(boot, stats::median(sample(z, replace = TRUE)) -
                               stats::median(sample(baseline, replace = TRUE)))
          interval <- stats::quantile(draws, c(0.025, 0.975), names = FALSE)
        }
        if (length(z) >= 2L && length(z) < 10L) {
          influence <- range(vapply(seq_along(z), function(i) {
            stats::median(z[-i]) - stats::median(baseline)
          }, numeric(1L)))
        }
      }
      data.frame(sample_type = d$sample_type[1L], group = label, n = length(z),
                 median = center, difference = difference, lower = interval[1L],
                 upper = interval[2L], leave_one_out_min = influence[1L],
                 leave_one_out_max = influence[2L])
    }))
  })
  summary <- do.call(rbind, unname(rows))
  bounds <- c("leave_one_out_min", "leave_one_out_max")
  influence <- summary[is.finite(summary[[bounds[1L]]]), c("sample_type", "group", bounds)]
  summary[bounds] <- NULL
  structure(summary, audit = audit, data = observations, influence = influence,
            reference = reference, variant_gene = x$gene[1L], expr = expr, grouping = group,
            provenance = attr(x, "provenance"), class = c("genMutEffect", "data.frame"))
}

mutEffectLabels <- function(group) {
  if (startsWith(group, "cna_")) {
    return(c(`0` = "Neutral", `-2` = "Deep deletion", `-1` = "Shallow deletion",
             `1` = "Gain", `2` = "Amplification"))
  }
  if (group == "status") {
    return(c(no_mutation_reported = "No reported\nvariant", mutation_reported = "Reported\nvariant"))
  }
  c(no_mutation_reported = "No reported\nvariant", missense_only = "Missense\nonly",
    stop_splice = "Stop-gain /\nsplice-site", frameshift = "Frameshift",
    other_or_mixed = "Other / mixed")
}
