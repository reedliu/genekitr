# Analysis plans: a checked, editable description of Genekitr calls.
#
# A plan is a list with `slots` (named values with their origin) and ordered
# `steps`. Each step compiles to one R assignment. runPlan() evaluates the same
# expressions that planScript() prints, so the exported script and the
# interactive result cannot drift apart.

askPlanVersion <- "0.1"

askOr <- function(x, y) if (is.null(x)) y else x

# Registered functions that a plan may call. `genes` lists arguments whose
# values must come from a gene slot. `network` marks calls that query a
# public source and can be frozen for offline reruns.
askRegistry <- function() {
  list(
    transId = list(
      network = TRUE, required = c("id", "transTo"), genes = "id",
      args = c("id", "transTo", "org", "unique", "keepNA"),
      enum = list(transTo = c("entrez", "symbol", "ensembl", "uniprot"),
                  org = c("human", "mouse", "hs", "mm")),
      outbound = "id"),
    genExpr = list(
      network = TRUE, required = c("id", "atlas"), genes = "id",
      args = c("id", "atlas", "study", "tissue", "org", "output", "cell", "condition"),
      enum = list(atlas = c("toil", "tcga", "tumor", "gtex", "immune", "cell", "dice", "dev", "fetal"),
                  org = c("human", "mouse"),
                  output = c("simple", "full", "data", "status", "sources", "top", "contrast")),
      outbound = c("id", "study", "tissue", "cell")),
    genMut = list(
      network = TRUE, required = c("id", "study"), genes = c("id", "expr", "cna"),
      args = c("id", "study", "output", "expr", "meth", "cna", "classify"),
      enum = list(output = c("simple", "full", "samples", "probes")),
      outbound = c("id", "study", "expr", "meth", "cna")),
    genCor = list(
      network = FALSE, required = c("data", "x", "y"), genes = character(),
      args = c("data", "x", "y", "method", "by", "adjust", "boot"),
      enum = list(method = c("spearman", "pearson")),
      refs = "data", seed_when = c("by", "adjust"))
  )
}

askStepKinds <- c("call", "input", "filter", "complete", "summarize")
askFilterOps <- c("in", "not_in", "equals", "ends_with")
askSummaryFuns <- c("median", "mean", "max", "min")

# The field that marks each step type: a filter step is written with `keep`.
askStepFields <- c(call = "call", input = "input", filter = "keep", complete = "complete", summarize = "summarize")

askStepKind <- function(step) {
  kind <- names(askStepFields)[askStepFields %in% names(step)]
  if (length(kind) != 1L) NA_character_ else kind
}

# Convert parsed JSON (or a hand-built list) to the canonical in-memory form.
askNormalize <- function(plan) {
  if (inherits(plan, "gk_plan")) return(plan)
  if (!is.list(plan)) stop("A plan must be a list or a JSON file path.", call. = FALSE)
  flat <- function(x) {
    if (is.list(x) && is.null(names(x)) && all(vapply(x, function(v) is.atomic(v) && length(v) <= 1L, logical(1)))) {
      if (!length(x)) return(character())
      return(unlist(x, use.names = FALSE))
    }
    x
  }
  plan$slots <- lapply(askOr(plan$slots, list()), function(slot) {
    if (!is.list(slot) || is.null(names(slot))) slot <- list(value = slot, origin = "user")
    slot$value <- flat(slot$value)
    slot
  })
  plan$inputs <- askOr(plan$inputs, list())
  plan$steps <- lapply(askOr(plan$steps, list()), function(step) {
    if (!is.null(step$args)) step$args <- lapply(step$args, flat)
    for (field in c("by", "order", "columns")) if (!is.null(step[[field]])) step[[field]] <- flat(step[[field]])
    if (!is.null(step$levels)) step$levels <- lapply(step$levels, flat)
    if (!is.null(step$keep)) {
      step$keep <- lapply(step$keep, function(cond) {
        cond$value <- flat(cond$value)
        cond
      })
    }
    step
  })
  structure(plan, class = "gk_plan")
}

askAsPlan <- function(plan) {
  if (is.character(plan) && length(plan) == 1L && file.exists(plan)) return(readPlan(plan))
  askNormalize(plan)
}

# Replace "{slot}" placeholders. A string that is exactly "{slot}" takes the
# whole slot value; otherwise the slot must be a single value.
askFill <- function(x, slots) {
  if (is.list(x)) return(lapply(x, askFill, slots = slots))
  if (!is.character(x)) return(x)
  pattern <- "\\{([A-Za-z_][A-Za-z0-9_]*)\\}"
  if (length(x) == 1L && grepl(paste0("^", pattern, "$"), x)) {
    name <- sub(paste0("^", pattern, "$"), "\\1", x)
    if (is.null(slots[[name]])) stop("The plan has no slot named '", name, "'.", call. = FALSE)
    return(slots[[name]]$value)
  }
  out <- x
  for (i in seq_along(out)) {
    names_used <- regmatches(out[i], gregexpr(pattern, out[i]))[[1]]
    for (token in names_used) {
      name <- substr(token, 2L, nchar(token) - 1L)
      value <- slots[[name]]$value
      if (is.null(value)) stop("The plan has no slot named '", name, "'.", call. = FALSE)
      if (length(value) != 1L) stop("Slot '", name, "' must hold one value to use inside text.", call. = FALSE)
      out[i] <- sub(token, value, out[i], fixed = TRUE)
    }
  }
  out
}

askPlaceholders <- function(x) {
  if (is.list(x)) return(unique(unlist(lapply(x, askPlaceholders), use.names = FALSE)))
  if (!is.character(x)) return(character())
  hits <- unlist(regmatches(x, gregexpr("\\{[A-Za-z_][A-Za-z0-9_]*\\}", x)), use.names = FALSE)
  unique(substr(hits, 2L, nchar(hits) - 1L))
}

#' Check an analysis plan before running it
#'
#' Validate the structure, functions, arguments, gene sources and step links
#' of a Genekitr analysis plan without querying any data source.
#' @param plan A plan from \code{readPlan()}, \code{editPlan()} or
#'   \code{choosePlan()}, a list with the same fields, or a JSON file path.
#' @return A data frame with one row per problem: the step, the field, the
#'   problem and a suggested fix. An empty data frame means the plan passed.
#' @details Plans may only call registered Genekitr functions. Gene arguments
#'   must take their values from a slot whose name contains \code{genes}, so
#'   that every queried gene can be traced to the user's request. Bootstrap
#'   correlations require a \code{seed}. Column names and filter values are
#'   checked against the data when the plan runs.
#' @seealso \code{\link{runPlan}()}, \code{\link{planScript}()}
#' @examples
#' p <- readPlan(system.file("extdata", "plans", "tcf7l2-visual.json", package = "genekitr"))
#' checkPlan(p)
#' @export
checkPlan <- function(plan) {
  plan <- askAsPlan(plan)
  problems <- list()
  add <- function(step, field, problem, fix) {
    problems[[length(problems) + 1L]] <<- data.frame(step = step, field = field, problem = problem,
                                                     fix = fix, stringsAsFactors = FALSE)
  }
  if (!identical(as.character(plan$plan_version), askPlanVersion)) {
    add("plan", "plan_version", paste0("Unsupported plan version '", askOr(plan$plan_version, ""), "'."),
        paste0("Use plan_version \"", askPlanVersion, "\"."))
  }
  if (!is.character(plan$id) || length(plan$id) != 1L || !nzchar(plan$id)) {
    add("plan", "id", "The plan needs an id.", "Add a short unique id.")
  }
  if (!length(plan$steps)) add("plan", "steps", "The plan has no steps.", "Add at least one step.")
  registry <- askRegistry()
  slot_names <- names(plan$slots)
  gene_values <- unlist(lapply(plan$slots[grepl("genes", slot_names)], `[[`, "value"), use.names = FALSE)
  seen <- character()
  for (step in plan$steps) {
    id <- askOr(step$id, "")
    if (!is.character(id) || !grepl("^[A-Za-z][A-Za-z0-9_]*$", id)) {
      add(as.character(id), "id", "Step ids must start with a letter and use letters, digits or underscores.",
          "Rename the step.")
      next
    }
    if (id %in% seen) add(id, "id", "Duplicate step id.", "Give each step a unique id.")
    kind <- askStepKind(step)
    if (is.na(kind)) {
      add(id, "kind", paste0("Each step needs exactly one of the fields: ", paste(askStepFields, collapse = ", "), "."),
          "Fix the step type.")
      seen <- c(seen, id)
      next
    }
    for (name in setdiff(askPlaceholders(step), slot_names)) {
      add(id, name, paste0("Placeholder {", name, "} has no slot."), "Add the slot or fix the name.")
    }
    if (!is.null(step$from) && !(step$from %in% seen)) {
      add(id, "from", paste0("Step '", step$from, "' is not defined before this step."), "Reorder or fix 'from'.")
    }
    if (kind == "call") {
      spec <- registry[[step$call]]
      if (is.null(spec)) {
        add(id, "call", paste0("'", step$call, "' is not an allowed function."),
            paste0("Use one of: ", paste(names(registry), collapse = ", "), "."))
        seen <- c(seen, id)
        next
      }
      args <- askOr(step$args, list())
      unknown <- setdiff(names(args), spec$args)
      for (name in unknown) {
        add(id, name, paste0("'", name, "' is not an argument of ", step$call, "()."),
            paste0("Use: ", paste(spec$args, collapse = ", "), "."))
      }
      for (name in setdiff(spec$required, names(args))) {
        add(id, name, paste0(step$call, "() needs '", name, "'."), "Add the argument.")
      }
      filled <- tryCatch(askFill(args, plan$slots), error = function(e) NULL)
      if (!is.null(filled)) {
        for (name in intersect(names(spec$enum), names(filled))) {
          value <- filled[[name]]
          if (!is.character(value) || !all(value %in% spec$enum[[name]])) {
            add(id, name, paste0("Invalid value '", paste(value, collapse = ", "), "'."),
                paste0("Choose from: ", paste(spec$enum[[name]], collapse = ", "), "."))
          }
        }
        for (name in intersect(spec$genes, names(args))) {
          if (!is.list(args[[name]]) && !all(grepl("^\\{[A-Za-z0-9_]*genes[A-Za-z0-9_]*\\}$", args[[name]]))) {
            add(id, name, "Gene arguments must refer to a gene slot such as {genes}.",
                "Move the genes into a slot and refer to it.")
          } else if (!all(tolower(filled[[name]]) %in% tolower(gene_values))) {
            add(id, name, "Genes in this step are missing from the plan's gene slots.", "Add them to a gene slot.")
          }
        }
      }
      for (name in askOr(spec$refs, character())) {
        ref <- args[[name]]
        if (!is.list(ref) || is.null(ref$step) || !(ref$step %in% seen)) {
          add(id, name, paste0("'", name, "' must refer to an earlier step, e.g. {\"step\": \"s1\"}."),
              "Point it at an earlier step.")
        }
      }
      if (length(spec$seed_when) && any(spec$seed_when %in% names(args)) && is.null(step$seed)) {
        add(id, "seed", "Bootstrap intervals need a fixed seed.", "Add \"seed\": <integer> to the step.")
      }
    } else if (kind == "input") {
      input <- plan$inputs[[step$input]]
      if (is.null(input) || is.null(input$path)) {
        add(id, "input", paste0("Input '", step$input, "' has no path."), "Supply the local table path.")
      }
    } else {
      if (is.null(step$from)) add(id, "from", "This step needs 'from'.", "Name the input step.")
      if (kind == "filter") {
        for (cond in step$keep) {
          if (!is.character(cond$column) || length(cond$column) != 1L) {
            add(id, "keep", "Each condition needs one column.", "Set 'column'.")
          }
          if (!isTRUE(cond$op %in% askFilterOps)) {
            add(id, "keep", paste0("Unsupported filter '", askOr(cond$op, ""), "'."),
                paste0("Use: ", paste(askFilterOps, collapse = ", "), "."))
          }
        }
      }
      if (kind == "complete" && !length(step$columns)) {
        add(id, "columns", "List the measurement columns that must be complete.", "Set 'columns'.")
      }
      if (kind == "summarize") {
        if (!isTRUE(step$summarize %in% askSummaryFuns)) {
          add(id, "summarize", "Unsupported summary.", paste0("Use: ", paste(askSummaryFuns, collapse = ", "), "."))
        }
        if (!length(step$by) || !is.character(step$value)) {
          add(id, "by", "Summaries need 'by' columns and a 'value' column.", "Set 'by' and 'value'.")
        }
      }
    }
    seen <- c(seen, id)
  }
  if (!is.null(plan$main) && !(plan$main %in% seen)) {
    add("plan", "main", paste0("Main step '", plan$main, "' is not defined."), "Point 'main' at a step.")
  }
  if (!length(problems)) {
    return(data.frame(step = character(), field = character(), problem = character(), fix = character()))
  }
  do.call(rbind, problems)
}

askStopIfInvalid <- function(plan) {
  problems <- checkPlan(plan)
  if (nrow(problems)) {
    lines <- paste0("  ", problems$step, " / ", problems$field, ": ", problems$problem, " ", problems$fix)
    stop("The plan did not pass checkPlan():\n", paste(lines, collapse = "\n"), call. = FALSE)
  }
  invisible(plan)
}

askArgValue <- function(value) {
  if (is.list(value) && !is.null(value$step)) return(as.name(value$step))
  value
}

# Compile one step to a list of R calls (usually one assignment).
askCompile <- function(step, plan) {
  id <- as.name(step$id)
  kind <- askStepKind(step)
  col <- function(from, column) call("[[", as.name(from), column)
  if (kind == "call") {
    args <- lapply(askFill(askOr(step$args, list()), plan$slots), askArgValue)
    fun <- as.call(c(list(as.name(step$call)), args))
    out <- list(call("<-", id, fun))
    if (!is.null(step$seed)) out <- c(list(call("set.seed", as.integer(step$seed))), out)
    return(out)
  }
  if (kind == "input") {
    path <- plan$inputs[[step$input]]$path
    return(list(bquote(.(id) <- utils::read.csv(.(path), check.names = FALSE))))
  }
  from <- as.name(step$from)
  if (kind == "filter") {
    conds <- lapply(step$keep, function(cond) {
      x <- col(step$from, askFill(cond$column, plan$slots))
      value <- askFill(cond$value, plan$slots)
      switch(cond$op,
             "in" = call("%in%", x, value),
             "not_in" = call("!", call("%in%", x, value)),
             "equals" = call("==", x, value),
             "ends_with" = call("endsWith", x, value))
    })
    cond <- Reduce(function(a, b) call("&", a, b), conds)
    return(list(bquote(.(id) <- .(from)[which(.(cond)), , drop = FALSE])))
  }
  if (kind == "complete") {
    columns <- askFill(step$columns, plan$slots)
    cond <- Reduce(function(a, b) call("&", a, b), lapply(columns, function(x) call("is.finite", col(step$from, x))))
    return(list(bquote(.(id) <- .(from)[which(.(cond)), , drop = FALSE])))
  }
  # summarize
  by <- askFill(step$by, plan$slots)
  value <- askFill(step$value, plan$slots)
  fun <- call("::", as.name("stats"), as.name(step$summarize))
  if (step$summarize %in% c("max", "min", "mean")) fun <- as.name(step$summarize)
  out <- list(bquote(.(id) <- stats::aggregate(.(from)[.(value)], by = .(from)[.(by)], FUN = .(fun))))
  if (!isFALSE(step$count)) {
    out <- c(out, list(bquote(.(id)$n <- stats::aggregate(.(from)[.(value)], by = .(from)[.(by)],
                                                           FUN = length)[[.(value)]])))
  }
  if (length(step$order)) {
    keys <- lapply(step$order, function(x) {
      levels <- step$levels[[x]]
      if (is.null(levels)) col(step$id, x) else call("match", col(step$id, x), levels)
    })
    ord <- as.call(c(list(as.name("order")), keys))
    out <- c(out, list(bquote(.(id) <- .(id)[.(ord), , drop = FALSE]),
                       bquote(rownames(.(id)) <- NULL)))
  }
  out
}

# Turn free text into R comment lines. Every line, including those after an
# embedded line break, starts with "# ", so no text can become code.
askComment <- function(x) {
  if (is.null(x)) return(character())
  lines <- unlist(strsplit(as.character(x), "\r\n|\r|\n|\u2028|\u2029", perl = TRUE), use.names = FALSE)
  paste0("# ", lines)
}

askDeparse <- function(expr) paste(deparse(expr, width.cutoff = 70L), collapse = "\n")

askCallHash <- function(step, plan) {
  digest::digest(vapply(askCompile(step, plan), askDeparse, character(1)), algo = "sha256")
}

#' Export a plan as an R script
#'
#' Write the Genekitr calls of a plan as a standalone R script that does not
#' need the plan, the plan runner or a language model.
#' @param plan A plan or JSON path.
#' @param frozen Optional folder created by \code{runPlan(freeze = )}. Network
#'   steps then read the saved inputs and check their SHA-256 before use.
#' @param file Optional path for the script.
#' @return The script as a character string, invisibly when \code{file} is set.
#' @seealso \code{\link{runPlan}()}
#' @examples
#' p <- readPlan(system.file("extdata", "plans", "tcf7l2-visual.json", package = "genekitr"))
#' cat(planScript(p))
#' @export
planScript <- function(plan, frozen = NULL, file = NULL) {
  plan <- askAsPlan(plan)
  askStopIfInvalid(plan)
  manifest <- if (!is.null(frozen)) askReadManifest(frozen) else NULL
  registry <- askRegistry()
  header <- c(
    askComment(paste0("Genekitr ", utils::packageVersion("genekitr"), " | plan ", plan$id,
                      if (!is.null(plan$parent)) paste0(" (from ", plan$parent, ")"), " | ", Sys.Date())),
    askComment(plan$title),
    if (!is.null(frozen)) c("# Network steps read frozen inputs. Run from the frozen folder or pass it as",
                            "# the first argument: Rscript script.R <frozen folder>"),
    "library(genekitr)")
  if (!is.null(frozen)) {
    header <- c(header, "frozen <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else \".\"",
                "checked <- function(file, sha256, csv = FALSE) {",
                "  path <- file.path(frozen, file)",
                "  stopifnot(identical(digest::digest(path, file = TRUE, algo = \"sha256\"), sha256))",
                "  if (csv) utils::read.csv(path, check.names = FALSE) else readRDS(path)",
                "}")
  }
  body <- unlist(lapply(plan$steps, function(step) {
    code <- vapply(askCompile(step, plan), askDeparse, character(1))
    if (!is.null(manifest) && askStepKind(step) == "call" && isTRUE(registry[[step$call]]$network)) {
      entry <- askFrozenEntry(frozen, manifest, step, plan)
      code <- c(askComment(code),
                askDeparse(call("<-", as.name(step$id), call("checked", entry$file, entry$sha256))))
    }
    copy <- if (!is.null(manifest) && askStepKind(step) == "input") askFrozenInput(frozen, manifest, step)
    if (!is.null(copy)) {
      code <- c("# Local table copied into the frozen folder (it stays on this computer)",
                askDeparse(call("<-", as.name(step$id), call("checked", copy$file, copy$sha256, csv = TRUE))))
    }
    c(askComment(step$note), code)
  }), use.names = FALSE)
  script <- paste(c(header, body, if (!is.null(plan$main)) plan$main), collapse = "\n")
  if (!is.null(file)) {
    writeLines(script, file, useBytes = TRUE)
    return(invisible(script))
  }
  script
}

#' Read or write an analysis plan
#'
#' Plans are stored as JSON so that they can be inspected, edited, shared and
#' rerun in R or another interface.
#' @param path Path to a plan JSON file.
#' @param plan A plan.
#' @param include_question Keep the original question text when writing.
#'   Defaults to \code{FALSE} so that shared plans do not reveal it.
#' @return \code{readPlan()} returns a plan. \code{writePlan()} returns the
#'   path invisibly.
#' @seealso \code{\link{checkPlan}()}, \code{\link{runPlan}()}
#' @examples
#' p <- readPlan(system.file("extdata", "plans", "tcf7l2-visual.json", package = "genekitr"))
#' p
#' path <- writePlan(p, tempfile(fileext = ".json"))
#' identical(readPlan(path), p)
#' @export
readPlan <- function(path) {
  if (!is.character(path) || length(path) != 1L || !file.exists(path)) {
    stop("Supply the path of an existing plan JSON file.", call. = FALSE)
  }
  askNormalize(jsonlite::fromJSON(path, simplifyVector = FALSE))
}

#' @rdname readPlan
#' @export
writePlan <- function(plan, path, include_question = FALSE) {
  plan <- askAsPlan(plan)
  out <- unclass(plan)
  if (!include_question) out$question <- NULL
  writeLines(jsonlite::toJSON(out, auto_unbox = TRUE, pretty = TRUE, null = "null", digits = NA),
             path, useBytes = TRUE)
  invisible(path)
}

#' Change the values in an analysis plan
#'
#' Set slot values, such as genes, tissue labels or probes, and get a new plan
#' that records its parent. The original plan and its results are unchanged.
#' @param plan A plan or JSON path.
#' @param ... Named slot values, such as \code{probe = "cg15837913"}.
#' @param .id Optional id for the new plan.
#' @return A new plan whose \code{parent} is the id of \code{plan}.
#' @seealso \code{\link{compareResults}()}
#' @examples
#' p <- readPlan(system.file("extdata", "plans", "cd274-skcm-probe.json", package = "genekitr"))
#' p2 <- editPlan(p, probe = "cg15837913")
#' p2
#' @export
editPlan <- function(plan, ..., .id = NULL) {
  plan <- askAsPlan(plan)
  values <- list(...)
  if (!length(values) || is.null(names(values)) || any(!nzchar(names(values)))) {
    stop("Supply named slot values, such as probe = \"cg15837913\".", call. = FALSE)
  }
  unknown <- setdiff(names(values), names(plan$slots))
  if (length(unknown)) {
    stop("Unknown slot: ", paste(unknown, collapse = ", "), ". Slots in this plan: ",
         paste(names(plan$slots), collapse = ", "), ".", call. = FALSE)
  }
  out <- plan
  for (name in names(values)) {
    out$slots[[name]]$value <- values[[name]]
    out$slots[[name]]$origin <- "edit"
    out$slots[[name]]$text <- NULL
  }
  out$parent <- plan$id
  out$id <- askOr(.id, paste0(plan$id, "-edit"))
  askStopIfInvalid(out)
  out
}

#' @export
print.gk_plan <- function(x, ...) {
  cat("Genekitr plan ", x$id, if (!is.null(x$parent)) paste0(" (from ", x$parent, ")"), "\n", sep = "")
  if (!is.null(x$title)) cat(x$title, "\n", sep = "")
  if (length(x$slots)) {
    cat("\nSlots\n")
    for (name in names(x$slots)) {
      slot <- x$slots[[name]]
      cat("  ", format(name, width = 18), paste(slot$value, collapse = ", "),
          "  [", askOr(slot$origin, "user"), "]", if (!is.null(slot$why)) paste0(" ", slot$why), "\n", sep = "")
    }
  }
  if (!is.null(x$model)) {
    cat("\nRead by local model ", askOr(x$model$name, ""), " (", askOr(x$model$digest, "unknown digest"), ")\n", sep = "")
  }
  for (pre in x$prechecks) cat("Precheck sent ", pre$fields, " to ", pre$call, "\n", sep = "")
  for (note in x$notes) cat("Note: ", note, "\n", sep = "")
  problems <- checkPlan(x)
  cat("\nSteps\n")
  if (nrow(problems)) {
    for (i in seq_len(nrow(problems))) cat("  ! ", problems$step[i], " / ", problems$field[i], ": ",
                                           problems$problem[i], "\n", sep = "")
  } else {
    for (step in x$steps) {
      code <- vapply(askCompile(step, x), askDeparse, character(1))
      cat(paste0("  ", gsub("\n", "\n  ", code, fixed = TRUE)), sep = "\n")
    }
  }
  invisible(x)
}
