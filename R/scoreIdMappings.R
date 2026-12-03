#' Measure ID conversion accuracy and coverage
#'
#' Evaluate conversion tools on the same queries and reference mappings.
#'
#' @param queries Data frame with unique \code{query_id}, \code{input_id},
#'   \code{task} (unique, ambiguous, negative), \code{stratum}, and
#'   \code{cluster_id}. Cluster IDs group related queries for paired resampling.
#' @param truth Data frame of \code{query_id}, \code{target_id}. One target is
#'   required for unique tasks, at least two for ambiguous tasks, none for negative.
#' @param predictions Data frame of \code{tool}, \code{query_id}, \code{target_id}.
#'   No row represents an empty result. Repeated identical target rows count once.
#' @param runs Data frame of \code{tool}, \code{query_id}, \code{status}, exactly
#'   one row per tool and query. Status is ok, error, or unsupported.
#'
#' @return A list. Read \code{metrics} for coverage, correct yield and
#'   candidate-set precision and recall by tool, task and stratum. Use
#'   \code{per_query} to see which inputs were missed or mapped incorrectly.
#'   \code{definitions} explains the calculation of each measure.
#' @details All targets must share the reference namespace. An error or
#'   unsupported query is never rewarded as correct abstention. End-to-end
#'   coverage and correct yield include every query in the denominator; selective
#'   accuracy conditions on a single returned target. Candidate precision/recall
#'   are micro-averaged over ok runs only, with evaluated counts reported.
#'   Negative false acceptance and ambiguous forced uniqueness condition on ok
#'   runs, so they must be interpreted alongside completion rates.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#scoreid}{Online function guide}
#' @export
#' @examples
#' q <- data.frame(query_id = c("q1", "q2"), input_id = c("A", "NONE"),
#'                 task = c("unique", "negative"), stratum = c("symbol", "invalid"),
#'                 cluster_id = c("g1", "invalid1"))
#' t <- data.frame(query_id = "q1", target_id = "1")
#' p <- data.frame(tool = "demo", query_id = "q1", target_id = "1")
#' r <- data.frame(tool = "demo", query_id = q$query_id, status = "ok")
#' scoreId(q, t, p, r)$metrics
scoreId <- function(queries, truth, predictions, runs) {
  required <- function(x, cols, name) {
    if (!is.data.frame(x) || anyDuplicated(names(x)) || !all(cols %in% names(x))) {
      stop(paste0("Invalid ", name, " schema; required: ", paste(cols, collapse = ", ")),
           call. = FALSE)
    }
    for (col in cols) {
      if (!(is.atomic(x[[col]]) || is.factor(x[[col]])) || !is.null(dim(x[[col]]))) {
        stop(paste0(name, " columns must be atomic vectors."), call. = FALSE)
      }
      x[[col]] <- as.character(x[[col]])
      if (anyNA(x[[col]]) || any(!nzchar(trimws(x[[col]])))) {
        stop(paste0(name, " contains missing or blank fields."), call. = FALSE)
      }
    }
    x
  }
  queries <- required(queries, c("query_id", "input_id", "task", "stratum", "cluster_id"), "queries")
  queries <- queries[c("query_id", "input_id", "task", "stratum", "cluster_id")]
  truth <- required(truth, c("query_id", "target_id"), "truth")
  predictions <- required(predictions, c("tool", "query_id", "target_id"), "predictions")
  runs <- required(runs, c("tool", "query_id", "status"), "runs")
  if (!nrow(queries) || anyDuplicated(queries$query_id) ||
      !all(queries$task %in% c("unique", "ambiguous", "negative")) ||
      any(queries$stratum == "ALL")) {
    stop("Queries need unique IDs, valid tasks, and strata other than ALL.", call. = FALSE)
  }
  if (!nrow(runs) || !all(runs$status %in% c("ok", "error", "unsupported")) ||
      anyDuplicated(runs[c("tool", "query_id")])) {
    stop("Runs need one row per tool/query and valid status.", call. = FALSE)
  }
  if (any(!truth$query_id %in% queries$query_id) ||
      any(!runs$query_id %in% queries$query_id) ||
      any(!predictions$query_id %in% queries$query_id) ||
      any(!predictions$tool %in% runs$tool)) {
    stop("Unknown query or tool identifiers.", call. = FALSE)
  }
  tools <- unique(runs$tool)
  if (nrow(runs) != length(tools) * nrow(queries) ||
      any(vapply(split(runs$query_id, runs$tool),
                 function(x) !setequal(x, queries$query_id), logical(1)))) {
    stop("Every tool must explicitly report a run status for every query.", call. = FALSE)
  }
  truth <- unique(truth[c("query_id", "target_id")])
  predictions <- unique(predictions[c("tool", "query_id", "target_id")])
  gold <- split(truth$target_id, factor(truth$query_id, levels = queries$query_id))
  nt <- lengths(gold)
  if (any(queries$task == "unique" & nt != 1L) ||
      any(queries$task == "ambiguous" & nt < 2L) ||
      any(queries$task == "negative" & nt != 0L)) {
    stop("Truth target counts do not match the declared tasks.", call. = FALSE)
  }
  blocks <- lapply(tools, function(tool) {
    p <- predictions[predictions$tool == tool, , drop = FALSE]
    pred <- split(p$target_id, factor(p$query_id, levels = queries$query_id))
    r <- runs[runs$tool == tool, , drop = FALSE]
    status <- r$status[match(queries$query_id, r$query_id)]
    np <- lengths(pred)
    if (any(status != "ok" & np > 0L)) {
      stop("Failed/unsupported runs cannot contain predictions.", call. = FALSE)
    }
    tp <- vapply(seq_along(gold), function(i) length(intersect(gold[[i]], pred[[i]])), integer(1))
    data.frame(tool = tool, queries, status = status, n_truth = nt, n_returned = np,
               tp = tp, fp = np - tp, fn = nt - tp,
               returned = status == "ok" & np > 0L,
               accepted_unique = status == "ok" & np == 1L,
               correct_unique = status == "ok" & np == 1L & nt == 1L & tp == 1L,
               exact_set = status == "ok" & np == nt & tp == nt,
               forced_unique = status == "ok" & nt > 1L & np == 1L,
               stringsAsFactors = FALSE)
  })
  per_query <- do.call(rbind, blocks)
  ratio <- function(a, b) if (b == 0L) NA_real_ else a / b
  aggregate_one <- function(x, stratum) {
    ok <- x$status == "ok"
    task <- x$task[1]
    unique_task <- task == "unique"
    data.frame(tool = x$tool[1], task = task, stratum = stratum,
               n_queries = nrow(x), n_evaluated = sum(ok),
               n_error = sum(x$status == "error"),
               n_unsupported = sum(x$status == "unsupported"),
               n_returned = sum(x$returned),
               n_accepted_unique = sum(x$accepted_unique),
               n_correct_unique = if (unique_task) sum(x$correct_unique) else NA_integer_,
               completion_rate = mean(ok),
               return_coverage = mean(x$returned),
               correct_yield = if (unique_task) mean(x$correct_unique) else NA_real_,
               selective_accuracy = if (unique_task)
                 ratio(sum(x$correct_unique), sum(x$accepted_unique)) else NA_real_,
               wrong_unique_yield = if (unique_task)
                 mean(x$accepted_unique & !x$correct_unique) else NA_real_,
               multivalued_yield = if (unique_task)
                 mean(ok & x$n_returned > 1L) else NA_real_,
               exact_set_yield = mean(x$exact_set),
               candidate_tp = sum(x$tp[ok]), candidate_fp = sum(x$fp[ok]),
               candidate_fn = sum(x$fn[ok]),
               candidate_precision = ratio(sum(x$tp[ok]), sum(x$tp[ok] + x$fp[ok])),
               candidate_recall = ratio(sum(x$tp[ok]), sum(x$tp[ok] + x$fn[ok])),
               forced_unique_rate = if (task == "ambiguous")
                 ratio(sum(x$forced_unique), sum(ok)) else NA_real_,
               false_acceptance_rate = if (task == "negative")
                 ratio(sum(x$returned), sum(ok)) else NA_real_,
               correct_rejection_yield = if (task == "negative")
                 mean(ok & x$n_returned == 0L) else NA_real_,
               stringsAsFactors = FALSE)
  }
  summaries <- list()
  for (tool in tools) {
    for (task in unique(queries$task)) {
      x <- per_query[per_query$tool == tool & per_query$task == task, , drop = FALSE]
      summaries[[length(summaries) + 1L]] <- aggregate_one(x, "ALL")
      for (stratum in unique(x$stratum)) {
        summaries[[length(summaries) + 1L]] <-
          aggregate_one(x[x$stratum == stratum, , drop = FALSE], stratum)
      }
    }
  }
  list(per_query = per_query, metrics = do.call(rbind, summaries), queries = queries,
       definitions = list(
         primary = "Correct unique mappings / all unique-task queries; errors and unsupported calls stay in denominator.",
         selective = "Correct unique mappings / ok runs returning exactly one target.",
         set_metrics = "Micro TP/FP/FN over ok runs only; inspect completion and exact-set yield alongside.",
         safety = "Ambiguous forced uniqueness and negative false acceptance use ok-run denominators.",
         no_auc = "No ROC/PR AUC: predictions do not have comparable validated confidence scores.",
         truth_scope = "Reference-defined mappings at a frozen release, not inferred user intent."))
}

#' Compare correct ID conversion yield
#'
#' Compare two tools on the same benchmark queries and estimate uncertainty by
#' resampling related queries together.
#' @param benchmark Result of \code{scoreId()}.
#' @param tool_a,tool_b Tool labels to compare; difference is A minus B.
#' @param stratum Optional unique-task stratum; NULL uses all unique-task queries.
#' @param n_boot Number of paired cluster bootstrap replicates, at least 100.
#' @param seed Nonnegative integer seed. The caller's RNG state is restored.
#' @param conf_level Confidence level strictly between zero and one.
#' @return A one-row data frame. \code{correct_yield_difference} is the fraction of
#'   correct unique conversions for tool A minus tool B. \code{lower} and \code{upper}
#'   give the confidence interval when at least two clusters are available.
#' @details Resample clusters, retaining all paired queries in each selected
#'   cluster. Intervals describe variation over these benchmark clusters, not all
#'   possible user inputs. This is not a hypothesis test or evidence of causality.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#compareid}{Online function guide}
#' @export
#' @examples
#' \dontrun{
#' # benchmark is returned by scoreId() with results for both tools.
#' compareId(benchmark, "genekitr", "bitr")
#' }
compareId <- function(benchmark, tool_a, tool_b, stratum = NULL,
                               n_boot = 2000, seed = 1, conf_level = 0.95) {
  scalar <- function(x) is.character(x) && length(x) == 1L && !is.na(x)
  integer_scalar <- function(x, minimum) {
    is.numeric(x) && !is.complex(x) && length(x) == 1L &&
      is.finite(x) && x >= minimum && x <= .Machine$integer.max && x == floor(x)
  }
  if (!is.list(benchmark) || !is.data.frame(benchmark$per_query) ||
      !all(c("tool", "task", "stratum", "query_id", "cluster_id", "correct_unique") %in%
           names(benchmark$per_query))) {
    stop("Provide a scoreId() result.", call. = FALSE)
  }
  if (!scalar(tool_a) || !scalar(tool_b) || tool_a == tool_b ||
      (!is.null(stratum) && !scalar(stratum)) ||
      !integer_scalar(n_boot, 100) || !integer_scalar(seed, 0) ||
      !is.numeric(conf_level) || is.complex(conf_level) ||
      length(conf_level) != 1L || !is.finite(conf_level) ||
      conf_level <= 0 || conf_level >= 1) {
    stop("Invalid tools, stratum or bootstrap settings.", call. = FALSE)
  }
  x <- benchmark$per_query
  x <- x[x$task == "unique", , drop = FALSE]
  if (!is.null(stratum)) x <- x[x$stratum == stratum, , drop = FALSE]
  a <- x[x$tool == tool_a, , drop = FALSE]
  b <- x[x$tool == tool_b, , drop = FALSE]
  if (!nrow(a) || nrow(a) != nrow(b) || !setequal(a$query_id, b$query_id)) {
    stop("Comparison requires paired unique-task queries for both tools.", call. = FALSE)
  }
  b <- b[match(a$query_id, b$query_id), , drop = FALSE]
  delta <- as.integer(a$correct_unique) - as.integer(b$correct_unique)
  cluster <- split(seq_along(delta), a$cluster_id)
  n_clusters <- length(cluster)
  limits <- c(NA_real_, NA_real_)
  if (n_clusters >= 2L) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit({
      if (had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
      else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
    }, add = TRUE)
    set.seed(seed)
    totals <- vapply(cluster, function(i) sum(delta[i]), numeric(1))
    sizes <- lengths(cluster)
    draws <- replicate(n_boot, {
      selected <- sample.int(n_clusters, n_clusters, replace = TRUE)
      sum(totals[selected]) / sum(sizes[selected])
    })
    limits <- as.numeric(stats::quantile(draws,
                         probs = c((1 - conf_level) / 2, (1 + conf_level) / 2),
                         names = FALSE))
  }
  data.frame(tool_a = tool_a, tool_b = tool_b,
             stratum = if (is.null(stratum)) "ALL" else stratum,
             n_queries = nrow(a), n_clusters = n_clusters,
             correct_yield_difference = mean(delta),
             lower = limits[1], upper = limits[2],
             conf_level = conf_level, n_boot = n_boot, seed = seed,
             interval_status = if (n_clusters >= 2L) "estimated" else "insufficient_clusters",
             stringsAsFactors = FALSE)
}

#' @rdname scoreId
#' @export
scoreIdMappings <- scoreId

#' @rdname compareId
#' @export
compareIdMappings <- compareId
