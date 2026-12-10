#' Run an analysis plan
#'
#' Check a plan, run its Genekitr calls and return the tables together with
#' sources, data versions, sample or donor counts and a rerunnable R script.
#' @param plan A plan from \code{readPlan()}, \code{editPlan()} or
#'   \code{choosePlan()}, or a plan JSON path.
#' @param frozen Optional folder written by an earlier \code{runPlan(freeze = )}.
#'   Network steps then read the saved results after checking their SHA-256,
#'   so the plan reruns offline.
#' @param freeze Optional new folder in which to save the result of every
#'   network step, a manifest with data versions, the plan and a script that
#'   reruns offline. An existing manifest is never overwritten.
#' @param refresh With \code{frozen}, query the public sources again and
#'   record whether each result differs from the frozen copy. Local tables
#'   still come from the frozen copy.
#' @param quiet Suppress progress messages from the underlying functions.
#'   Messages are kept in the result.
#' @return A \code{gk_result} list: \code{tables} (one per step),
#'   \code{main} (the main table), \code{counts} (donor or sample counts),
#'   \code{versions} (source, release, import and retrieval dates and a
#'   fingerprint of each network result), \code{requests} (fields sent to
#'   public sources), \code{inputs} (local tables and their SHA-256),
#'   \code{statements}, \code{next_steps}, \code{messages}, \code{plan}
#'   and \code{code}. Exploration plans add \code{choices}.
#' @details Only registered functions run. Every executed expression is the
#'   same as the line printed by \code{planScript()}. Local tables are read
#'   on this computer and are not sent anywhere. Network steps send only the
#'   listed query fields, recorded in \code{requests}.
#' @seealso \code{\link{checkPlan}()}, \code{\link{planScript}()},
#'   \code{\link{choosePlan}()}, \code{\link{compareResults}()}
#' @examples
#' \donttest{
#' p <- readPlan(system.file("extdata", "plans", "tcf7l2-visual.json", package = "genekitr"))
#' r <- runPlan(p, freeze = file.path(tempdir(), "tcf7l2-v1"))
#' r
#' r$counts
#' runPlan(p, frozen = file.path(tempdir(), "tcf7l2-v1"))
#' }
#' @export
runPlan <- function(plan, frozen = NULL, freeze = NULL, refresh = FALSE, quiet = TRUE) {
  askRunPlan(plan, frozen = frozen, freeze = freeze, refresh = refresh, quiet = quiet)
}

# Network results of an earlier result whose call is unchanged are reused, so a
# follow-up in genAsk() does not query the source again.
askReusable <- function(reuse, step, plan) {
  if (is.null(reuse)) return(NULL)
  hash <- askCallHash(step, plan)
  for (old in reuse$plan$steps) {
    if (identical(old$call, step$call) && !is.null(reuse$tables[[old$id]]) &&
        identical(askCallHash(old, reuse$plan), hash)) {
      version <- if (NROW(reuse$versions)) reuse$versions[reuse$versions$step == old$id, , drop = FALSE]
      return(list(value = reuse$tables[[old$id]], version = version))
    }
  }
  NULL
}

askRunPlan <- function(plan, frozen = NULL, freeze = NULL, refresh = FALSE, quiet = TRUE, reuse = NULL) {
  plan <- askAsPlan(plan)
  askStopIfInvalid(plan)
  registry <- askRegistry()
  manifest <- if (!is.null(frozen)) askReadManifest(frozen) else NULL
  if (!is.null(freeze)) {
    if (file.exists(file.path(freeze, "manifest.json"))) {
      stop("'", freeze, "' already holds a frozen run. Choose a new folder to keep both versions.", call. = FALSE)
    }
    dir.create(freeze, recursive = TRUE, showWarnings = FALSE)
  }
  env <- new.env(parent = asNamespace("genekitr"))
  messages <- character()
  versions <- list()
  requests <- list()
  inputs <- list()
  frozen_steps <- list()
  frozen_inputs <- list()
  for (step in plan$steps) {
    kind <- askStepKind(step)
    spec <- if (kind == "call") registry[[step$call]] else NULL
    network <- isTRUE(spec$network)
    exprs <- askCompile(step, plan)
    reused <- if (network && is.null(manifest) && is.null(freeze)) askReusable(reuse, step, plan)
    if (!is.null(reused)) {
      assign(step$id, reused$value, envir = env)
      row <- reused$version
      if (NROW(row)) {
        row$step <- step$id
        row$mode <- "reused"
        versions[[step$id]] <- row
      }
      next
    }
    if (network && !is.null(manifest) && !refresh) {
      value <- askLoadFrozen(frozen, manifest, step, plan)
      assign(step$id, value, envir = env)
      entry <- manifest$steps[[step$id]]
      versions[[step$id]] <- askVersionRow(step, entry$version, entry$fingerprint, mode = "frozen",
                                           retrieved = entry$retrieved)
      next
    }
    if (kind == "input") {
      copy <- if (!is.null(manifest)) askFrozenInput(frozen, manifest, step)
      if (!is.null(copy)) {  # local tables always come from the frozen copy
        assign(step$id, utils::read.csv(copy$path, check.names = FALSE), envir = env)
        inputs[[step$id]] <- data.frame(step = step$id, path = copy$path, sha256 = copy$sha256,
                                        stringsAsFactors = FALSE)
        next
      }
      inputs[[step$id]] <- askCheckInput(plan, step)
      if (!is.null(freeze)) {
        dir.create(file.path(freeze, "inputs"), showWarnings = FALSE)
        file <- file.path("inputs", paste0(step$id, ".csv"))
        file.copy(plan$inputs[[step$input]]$path, file.path(freeze, file))
        frozen_inputs[[step$id]] <- list(file = file, sha256 = inputs[[step$id]]$sha256)
      }
    }
    started <- Sys.time()
    value <- withCallingHandlers({
      tryCatch({
        for (expr in exprs) eval(expr, envir = env)
        get(step$id, envir = env)
      }, error = function(e) {
        if (!network) stop(e)
        stop("Step '", step$id, "' (", step$call, ") could not get data: ", conditionMessage(e),
             "\nNo partial result was saved. Retry later, or rerun an earlier frozen copy with ",
             "runPlan(plan, frozen = <folder>).", call. = FALSE)
      })
    }, message = function(m) {
      messages <<- c(messages, paste0(step$id, ": ", trimws(conditionMessage(m))))
      if (quiet) invokeRestart("muffleMessage")
    }, warning = function(w) {
      messages <<- c(messages, paste0(step$id, " (warning): ", conditionMessage(w)))
      invokeRestart("muffleWarning")
    })
    if (askStepKind(step) == "filter") askCheckFilterValues(step, plan, env)
    if (network) {
      args <- askFill(askOr(step$args, list()), plan$slots)
      version <- askSourceVersion(step$call, value, args)
      fingerprint <- askFingerprint(value)
      changed <- NA
      if (!is.null(manifest)) {
        old <- manifest$steps[[step$id]]$fingerprint
        changed <- if (is.null(old)) NA else !identical(old, fingerprint)
      }
      versions[[step$id]] <- askVersionRow(step, version, fingerprint, mode = "online",
                                           retrieved = as.character(Sys.Date()), changed = changed)
      requests[[step$id]] <- data.frame(
        step = step$id, call = step$call,
        fields = paste(unlist(lapply(intersect(spec$outbound, names(args)), function(name) {
          paste0(name, "=", paste(args[[name]], collapse = "|"))
        })), collapse = "; "),
        seconds = round(as.numeric(difftime(Sys.time(), started, units = "secs")), 3),
        stringsAsFactors = FALSE)
      if (!is.null(freeze)) {
        file <- paste0(step$id, ".rds")
        saveRDS(value, file.path(freeze, file))
        frozen_steps[[step$id]] <- list(
          file = file, call = step$call, call_hash = askCallHash(step, plan),
          sha256 = digest::digest(file.path(freeze, file), file = TRUE, algo = "sha256"),
          fingerprint = fingerprint, retrieved = as.character(Sys.Date()), version = version)
      }
    }
  }
  tables <- mget(vapply(plan$steps, `[[`, character(1), "id"), envir = env)
  main <- askOr(plan$main, plan$steps[[length(plan$steps)]]$id)
  result <- list(
    plan = plan, tables = tables, main = tables[[main]],
    counts = Filter(Negate(is.null), lapply(tables, askCounts)),
    versions = askBind(versions), requests = askBind(requests), inputs = askBind(inputs),
    messages = messages, frozen = askOr(freeze, frozen),
    code = planScript(plan, frozen = if (!is.null(frozen) && !refresh) frozen))
  result <- askInterpret(result)
  if (!is.null(freeze)) {
    manifest_out <- list(
      plan_id = plan$id, genekitr = as.character(utils::packageVersion("genekitr")),
      r = R.version.string, created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), steps = frozen_steps,
      inputs = frozen_inputs)
    writeLines(jsonlite::toJSON(manifest_out, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null",
                                digits = NA),
               file.path(freeze, "manifest.json"), useBytes = TRUE)
    writePlan(plan, file.path(freeze, "plan.json"))
    planScript(plan, frozen = freeze, file = file.path(freeze, "script.R"))
    result$code <- planScript(plan, frozen = freeze)
  }
  structure(result, class = "gk_result")
}

askBind <- function(rows) {
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(NULL)
  columns <- unique(unlist(lapply(rows, names), use.names = FALSE))
  rows <- lapply(rows, function(r) {
    for (column in setdiff(columns, names(r))) r[[column]] <- NA
    r[columns]
  })
  out <- do.call(rbind, unname(rows))
  rownames(out) <- NULL
  out
}

askReadManifest <- function(folder) {
  path <- file.path(folder, "manifest.json")
  if (!file.exists(path)) stop("No frozen run found in '", folder, "'. Run runPlan(freeze = ) first.", call. = FALSE)
  jsonlite::fromJSON(path, simplifyVector = FALSE)
}

# Shared by runPlan() and planScript(): a frozen result may only stand in for
# a step when the step's call is unchanged and the saved file is intact.
askFrozenEntry <- function(folder, manifest, step, plan) {
  entry <- manifest$steps[[step$id]]
  if (is.null(entry)) {
    stop("Step '", step$id, "' needs a network query but the frozen run has no saved result for it. ",
         "Run with refresh = TRUE, or freeze this plan.", call. = FALSE)
  }
  if (!identical(entry$call_hash, askCallHash(step, plan))) {
    stop("Step '", step$id, "' differs from the frozen call. Rerun it online with refresh = TRUE ",
         "or freeze the edited plan in a new folder.", call. = FALSE)
  }
  askFrozenFile(folder, entry, paste0("result for step '", step$id, "'"))
}

askFrozenInput <- function(folder, manifest, step) {
  copy <- manifest$inputs[[step$id]]
  if (is.null(copy)) return(NULL)
  askFrozenFile(folder, copy, paste0("copy of local table '", step$input, "'"))
}

askFrozenFile <- function(folder, entry, what) {
  if (!is.character(entry$file) || length(entry$file) != 1L ||
      !grepl("^(inputs/)?[A-Za-z][A-Za-z0-9_]*[.](rds|csv)$", entry$file) ||
      !is.character(entry$sha256) || !grepl("^[0-9a-f]{64}$", entry$sha256)) {
    stop("The frozen manifest entry for the ", what, " is malformed.", call. = FALSE)
  }
  path <- file.path(folder, entry$file)
  if (!file.exists(path) || !identical(digest::digest(path, file = TRUE, algo = "sha256"), entry$sha256)) {
    stop("The frozen ", what, " is missing or failed its SHA-256 check.", call. = FALSE)
  }
  entry$path <- path
  entry
}

askLoadFrozen <- function(folder, manifest, step, plan) {
  readRDS(askFrozenEntry(folder, manifest, step, plan)$path)
}

askCheckInput <- function(plan, step) {
  input <- plan$inputs[[step$input]]
  if (!file.exists(input$path)) stop("Local table '", input$path, "' was not found.", call. = FALSE)
  sha <- digest::digest(input$path, file = TRUE, algo = "sha256")
  if (!is.null(input$sha256) && !identical(input$sha256, sha)) {
    stop("Local table '", input$path, "' changed since the plan was made (SHA-256 differs).", call. = FALSE)
  }
  data.frame(step = step$id, path = input$path, sha256 = sha, stringsAsFactors = FALSE)
}

# Filter values must exist in the data. A misspelled or absent label would
# otherwise give an empty table that looks like a result.
askCheckFilterValues <- function(step, plan, env) {
  data <- get(step$from, envir = env)
  strict <- TRUE
  for (cond in step$keep) {
    column <- askFill(cond$column, plan$slots)
    if (!column %in% names(data)) {
      stop("Step '", step$id, "': column '", column, "' is not in step '", step$from, "'. Columns: ",
           paste(names(data), collapse = ", "), ".", call. = FALSE)
    }
    if (isTRUE(cond$allow_missing)) {
      strict <- FALSE
    } else if (cond$op %in% c("in", "equals")) {
      value <- askFill(cond$value, plan$slots)
      missing <- setdiff(value, data[[column]])
      if (length(missing)) {
        available <- sort(unique(as.character(data[[column]])))
        stop("Step '", step$id, "': ", paste0("'", missing, "'", collapse = ", "), " not found in column '",
             column, "'. Available values: ", paste(utils::head(available, 40L), collapse = " | "),
             if (length(available) > 40L) " ...", call. = FALSE)
      }
    }
  }
  value <- get(step$id, envir = env)
  if (strict && !nrow(value)) stop("Step '", step$id, "' kept no rows.", call. = FALSE)
}

# A fingerprint of the data values only. Retrieval dates in attributes change
# every day and should not count as a data change.
askFingerprint <- function(x) {
  if (is.data.frame(x)) {
    x <- as.list(x)
    x <- lapply(x, function(col) {
      attributes(col) <- attributes(col)[intersect(names(attributes(col)), c("levels", "class"))]
      col
    })
  }
  digest::digest(x, algo = "sha256")
}

askSourceVersion <- function(fun, value, args) {
  out <- list(source = NA_character_, release = NA_character_, imported = NA_character_, unit = NA_character_)
  if (fun == "transId") {
    av <- attr(value, "annotation_version")
    out$source <- "Genekitr shared gene annotation"
    out$release <- askOr(av$version, NA_character_)
    out$imported <- askOr(av$date, NA_character_)
  } else if (fun == "genMut") {
    p <- attr(value, "provenance")
    out$source <- paste(askOr(p$source, "cBioPortal"), askOr(p$study, ""))
    out$release <- paste(unlist(p[grepl("_profile$", names(p))]), collapse = "; ")
    out$imported <- askOr(p$study_import, NA_character_)
    out$unit <- paste(unlist(p[grepl("_unit$", names(p))]), collapse = "; ")
  } else if (fun == "genExpr") {
    org <- askOr(args$org, "human")
    src <- tryCatch(suppressMessages(genExpr(args$id[1], atlas = args$atlas[1], org = org, output = "sources")),
                    error = function(e) NULL)
    if (NROW(src)) {
      out$source <- src$release[1]
      out$unit <- src$unit[1]
      out$release <- src$url[1]
    }
    if (identical(args$atlas, "dev") && org == "human") {
      index <- getOption("genekitr.brainspan_index", brainSpanPublicIndex())
      out$release <- paste0("BrainSpan index release ", substr(basename(as.character(index)), 1L, 16L),
                            "; source ZIP sha256 c0e7293bcffd")
    } else if (identical(args$atlas, "dev") && org == "mouse") {
      out$release <- "Allen Brain Atlas API (live; no release id)"
    }
  }
  out
}

askVersionRow <- function(step, version, fingerprint, mode, retrieved, changed = NA) {
  data.frame(step = step$id, call = step$call, source = askOr(version$source, NA_character_),
             release = askOr(version$release, NA_character_), imported = askOr(version$imported, NA_character_),
             unit = askOr(version$unit, NA_character_), retrieved = retrieved,
             fingerprint = substr(fingerprint, 1L, 16L), mode = mode, changed_since_frozen = changed,
             stringsAsFactors = FALSE)
}

# Developmental ages as days after conception, for ordering stage labels.
askStageDays <- function(stage) {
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

# Denominators for each table: donors per region label, or samples with each
# measurement per sample type, or the pairs used by a correlation.
askCounts <- function(x) {
  if (is.list(x) && !is.data.frame(x) && is.data.frame(x$summary) && "pairs" %in% names(x$summary)) {
    keep <- intersect(c("group", "x", "y", "method", "estimate", "lower", "upper", "p", "pairs", "excluded", "status"),
                      names(x$summary))
    return(x$summary[keep])
  }
  if (!is.data.frame(x) || !nrow(x)) return(NULL)
  if (all(c("group", "stage", "donors") %in% names(x))) {
    keys <- unique(x[intersect(c("gene", "group"), names(x))])
    rows <- lapply(seq_len(nrow(keys)), function(i) {
      d <- merge(keys[i, , drop = FALSE], x, by = names(keys))
      d <- d[order(askStageDays(d$stage)), , drop = FALSE]
      data.frame(keys[i, , drop = FALSE], stages = length(unique(d$stage)), first_stage = d$stage[1],
                 last_stage = d$stage[nrow(d)], cells = nrow(d), single_donor = sum(d$donors == 1),
                 max_donors = max(d$donors), stringsAsFactors = FALSE, row.names = NULL)
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    return(out)
  }
  if (all(c("sample", "sample_type") %in% names(x))) {
    measures <- grep("^(expression|methylation|cna|protein)_", names(x), value = TRUE)
    rows <- lapply(unique(x$sample_type), function(type) {
      d <- x[x$sample_type == type, , drop = FALSE]
      out <- data.frame(sample_type = type, samples = nrow(d), patients = length(unique(d$patient)),
                        stringsAsFactors = FALSE)
      for (m in measures) out[[m]] <- sum(is.finite(d[[m]]))
      if (length(measures) > 1L) {
        out$all_measured <- sum(Reduce(`&`, lapply(d[measures], is.finite)))
      }
      out
    })
    return(do.call(rbind, rows))
  }
  NULL
}

#' @export
print.gk_result <- function(x, details = is.null(x$answer), ...) {
  if (!is.null(x$answer)) askPrintAnswer(x)
  if (!isTRUE(details)) return(invisible(x))
  if (!is.null(x$answer)) cat("\n")
  cat("Genekitr result for plan ", x$plan$id, if (!is.null(x$plan$parent)) paste0(" (from ", x$plan$parent, ")"),
      "\n", sep = "")
  if (!is.null(x$choices)) {
    cat("\nChoices\n")
    ch <- x$choices
    for (i in seq_len(nrow(ch))) {
      cat(sprintf("  %d. %s\n     Data: %s\n     Precheck: %s\n     Supports: %s\n     Cannot show: %s\n",
                  ch$choice[i], ch$question[i], ch$data[i], ch$precheck[i], ch$supports[i], ch$limits[i]))
    }
  } else if (is.data.frame(x$main)) {
    cat("\nMain table (", nrow(x$main), " rows)\n", sep = "")
    print(utils::head(x$main, 12L), row.names = FALSE)
  } else if (is.data.frame(x$main$summary)) {
    cat("\nMain result\n")
    print(x$main$summary, row.names = FALSE)
  }
  if (length(x$statements)) cat("\nFindings\n", paste0("  - ", x$statements, "\n"), sep = "")
  if (length(x$cautions)) cat("\nLimits\n", paste0("  - ", x$cautions, "\n"), sep = "")
  if (length(x$next_steps)) cat("\nNext steps\n", paste0("  - ", x$next_steps, "\n"), sep = "")
  if (NROW(x$versions)) {
    cat("\nData versions\n")
    print(x$versions[c("step", "source", "release", "imported", "retrieved", "mode", "changed_since_frozen")],
          row.names = FALSE, right = FALSE)
  }
  if (NROW(x$requests)) {
    cat("\nSent to public sources: ", paste0(x$requests$step, " (", x$requests$fields, ")", collapse = "; "), "\n",
        sep = "")
  } else if (NROW(x$versions)) {
    cat(if (all(x$versions$mode == "reused")) "\nNo network requests: data were reused from the earlier result.\n" else
      "\nNo network requests: all public data came from the frozen run.\n")
  }
  cat("\nSee $tables, $counts, $versions and $code. cat(x$code) prints the rerunnable script.\n")
  invisible(x)
}
