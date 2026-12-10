askIsCor <- function(x) {
  is.list(x) && !is.data.frame(x) && is.data.frame(x$summary) && "pairs" %in% names(x$summary)
}

askFormat <- function(x, digits = 3L) {
  format(signif(x, digits), scientific = FALSE, trim = TRUE, drop0trailing = TRUE, big.mark = ",")
}

# Correlation rows with the compared columns filled in. Grouped genCor()
# summaries omit x and y, so take them from the plan step.
askCorRows <- function(result, name) {
  s <- result$tables[[name]]$summary
  step <- Filter(function(st) identical(st$id, name), result$plan$steps)[[1]]
  args <- askFill(step$args, result$plan$slots)
  if (is.null(s$x)) s$x <- args$x
  if (is.null(s$y)) s$y <- args$y
  if (is.null(s$method)) s$method <- askOr(args$method, "spearman")
  s
}

# Statements are built from the result tables by fixed rules. No language
# model writes or rewords them.
askInterpret <- function(result) {
  plan <- result$plan
  task <- askOr(plan$task, "")
  main_id <- askOr(plan$main, plan$steps[[length(plan$steps)]]$id)
  statements <- character()
  cautions <- character()
  next_steps <- character()
  if (task == "explore") {
    result <- askExploreChoices(result)
    return(result)
  }
  if (task == "dev_expression") {
    counts <- result$counts[[main_id]]
    data <- result$main
    per_label <- NROW(counts) <= 6L
    for (g in unique(data$gene)) {
      d <- data[data$gene == g, , drop = FALSE]
      cg <- counts[counts$gene == g, , drop = FALSE]
      prefix <- if (length(unique(data$gene)) > 1L) paste0(g, ", ") else ""
      if (per_label) {
        for (i in seq_len(nrow(cg))) {
          statements <- c(statements, paste0(
            prefix, cg$group[i], ": ", cg$stages[i], " stages (", cg$first_stage[i], " to ", cg$last_stage[i],
            "); ", cg$single_donor[i], " of ", cg$cells[i], " stages have one donor; max donors ",
            cg$max_donors[i], "."))
        }
      } else {
        statements <- c(statements, paste0(
          prefix, nrow(cg), " region labels, ", nrow(d), " region-stage cells; ", sum(d$donors == 1),
          " cells have one donor. See x$counts for each label."))
      }
      top <- d[which.max(d$expression), ]
      statements <- c(statements, paste0(prefix, "highest median: ", top$group, " at ", top$stage, ", ",
                                         askFormat(top$expression), " (", top$donors, " donor",
                                         if (top$donors != 1) "s", ")."))
      multi <- d[d$donors >= 2, , drop = FALSE]
      if (nrow(multi)) {
        top2 <- multi[which.max(multi$expression), ]
        statements <- c(statements, paste0(prefix, "highest median with at least 2 donors: ", top2$group, " at ",
                                           top2$stage, ", ", askFormat(top2$expression), " (", top2$donors,
                                           " donors)."))
      }
    }
    if (NROW(data)) {
      share <- mean(data$donors == 1)
      if (share > 0) {
        cautions <- c(cautions, paste0(round(100 * share), "% of region-stage cells come from one donor. ",
                                       "A single cell cannot separate development from donor differences; ",
                                       "read trends from cells with at least 2 donors."))
      }
      if (length(unique(data$group)) > 1L) {
        cautions <- c(cautions, "Region labels differ in anatomical scope. Early samples can carry broader labels; compare labels separately.")
      }
    }
    next_steps <- c(next_steps,
                    "Cell types within fetal organs: genExpr(<gene>, atlas = \"fetal\").",
                    "Published studies: getPubmed(<gene>, add_term = <region>, evidence = TRUE).")
  }
  if (task == "dev_timeline") {
    data <- result$main
    for (g in unique(data$gene)) {
      d <- data[data$gene == g, , drop = FALSE]
      top <- d[which.max(d$expression), ]
      statements <- c(statements, paste0(g, ": highest median ISH energy at ", top$stage, " (",
                                         askFormat(top$expression), ", median of ", top$n, " region records)."))
    }
    cautions <- c(cautions,
                  "Allen ISH energy is a region-level signal from normal development; it does not assign cell types.",
                  "This reference comes from different animals than your experiment. Use it to compare direction and timing, not as evidence about your samples.")
    next_steps <- c(next_steps, "Compare with your own table: choose the 'own data' option of the exploration result.",
                    "Region detail: x$tables$s1 keeps every region and age.")
  }
  if (task == "meth_rna") {
    cors <- names(Filter(askIsCor, result$tables))
    rows <- lapply(stats::setNames(cors, cors), function(name) askCorRows(result, name))
    xs <- unique(unlist(lapply(rows, `[[`, "x")))
    for (name in cors) {
      s <- rows[[name]]
      for (i in seq_len(nrow(s))) {
        interval <- if (!is.null(s$lower) && is.finite(s$lower[i])) {
          sprintf(", 95%% bootstrap CI %.3f to %.3f", s$lower[i], s$upper[i])
        } else if (!is.null(s$p) && is.finite(s$p[i])) paste0(", P = ", format(s$p[i], digits = 2)) else ""
        statements <- c(statements, paste0(
          name, ": ", if (!is.null(s$group)) paste0(s$group[i], ", "), s$x[i], " vs ", s$y[i], ": ",
          askOr(s$method[i], "spearman"), " rho = ", sprintf("%.3f", s$estimate[i]), interval, "; ", s$pairs[i],
          " pairs, ", s$excluded[i], " excluded."))
      }
    }
    cautions <- c(cautions,
                  "A cross-sectional association between samples. It does not show that methylation regulates expression.",
                  "Bulk tumor samples mix tumor and immune cells; tumor purity is not adjusted.")
    if (length(xs) > 1L) {
      cautions <- c(cautions, paste0(length(xs), " measurement columns were compared (",
                                     paste(xs, collapse = ", "),
                                     "). Report whether the probe was chosen before seeing the results."))
    }
    next_steps <- c(next_steps,
                    "Probe annotation and coverage: genMut(<gene>, study = <study>, output = \"probes\").",
                    "Fix the probe and sample type in advance, then check an independent cohort.")
  }
  if (task == "own_table") {
    genes <- plan$slots$genes$value
    gene_col <- plan$slots$gene_col$value
    data <- result$main
    found <- intersect(genes, data[[gene_col]])
    absent <- setdiff(genes, data[[gene_col]])
    statements <- c(statements, paste0(length(found), " of ", length(genes), " genes appear in your table (",
                                       nrow(data), " rows)."))
    if (length(absent)) {
      cautions <- c(cautions, paste0("Not in your table: ", paste(absent, collapse = ", "),
                                     ". Absent means not tested or filtered, not zero change."))
    }
    next_steps <- c(next_steps, "Compare the direction in your table with the developmental reference option.")
  }
  not_applied <- plan$slots$not_applied$value
  if (length(not_applied)) {
    cautions <- c(cautions, paste0("Requested but not applied: ", paste0("'", not_applied, "'", collapse = ", "),
                                   ". These results include all samples regardless of it."))
  }
  result$statements <- statements
  result$cautions <- cautions
  result$next_steps <- next_steps
  result
}

askCounterpartGenes <- function(genes, org) {
  if (org == "mouse") toupper(genes) else paste0(toupper(substr(genes, 1L, 1L)), tolower(substring(genes, 2L)))
}

askTemplateDev <- function(genes, org, parent, suffix, origin) {
  base <- list(plan_version = askPlanVersion, parent = parent,
               slots = list(genes = list(value = genes, origin = origin), org = list(value = org, origin = origin)))
  if (org == "mouse") {
    plan <- c(base, list(
      id = paste0(parent, "-", suffix), task = "dev_timeline",
      title = "Developing mouse brain timeline (Allen ISH)",
      steps = list(
        list(id = "s1", call = "genExpr", args = list(id = "{genes}", atlas = "dev", org = "{org}", output = "full")),
        list(id = "s2", from = "s1", summarize = "median", by = c("gene", "stage", "age_days"),
             value = "expression", count = TRUE, order = c("gene", "stage"),
             levels = list(stage = c("E11.5", "E13.5", "E15.5", "E18.5", "P4", "P14", "P28", "P56")),
             note = "Median across Allen region records for each gene and age")),
      main = "s2"))
  } else {
    plan <- c(base, list(
      id = paste0(parent, "-", suffix), task = "dev_expression",
      title = "Human brain regions and ages (BrainSpan)",
      steps = list(list(id = "s1", call = "genExpr",
                        args = list(id = "{genes}", atlas = "dev", org = "{org}", output = "full"))),
      main = "s1"))
  }
  askNormalize(plan)
}

askTemplateOwn <- function(genes, parent) {
  askNormalize(list(
    plan_version = askPlanVersion, id = paste0(parent, "-own"), parent = parent, task = "own_table",
    title = "Your genes in your own table (read on this computer)",
    slots = list(genes = list(value = genes, origin = "explore"), gene_col = list(value = "gene", origin = "default")),
    inputs = list(table = list(path = NULL)),
    steps = list(list(id = "s1", input = "table"),
                 list(id = "s2", from = "s1",
                      keep = list(list(column = "{gene_col}", op = "in", value = "{genes}", allow_missing = TRUE)))),
    main = "s2"))
}

askExploreChoices <- function(result) {
  plan <- result$plan
  genes <- plan$slots$genes$value
  org <- plan$slots$org$value
  other <- if (org == "mouse") "human" else "mouse"
  ids <- result$tables$ids
  mapped <- if (is.data.frame(ids)) unique(ids$input_id[!is.na(ids[[ncol(ids)]])]) else character()
  status_line <- function(table) {
    if (!is.data.frame(table) || !"status" %in% names(table)) return("not checked")
    ok <- unique(table$input_id[table$status == "available"])
    paste0("available for ", length(ok), "/", length(unique(table$input_id)), " genes")
  }
  counterpart <- askCounterpartGenes(genes, org)
  choices <- data.frame(
    choice = 1:5,
    question = c(paste0("When and where are these genes expressed during ", org, " brain development?"),
                 "Do they change in my own experiment?",
                 paste0("What do the ", other, " counterparts (", paste(counterpart, collapse = ", "),
                        ") show during brain development?"),
                 "Which regulators or targets were reported in perturbation studies?",
                 "What has been published on these genes in my context?"),
    data = c(if (org == "mouse") "Allen Developing Mouse Brain Atlas (ISH, E11.5 to P56)" else
               "BrainSpan RNA-seq (region x age, with donor counts)",
             "Your differential expression or expression table (stays on this computer)",
             if (other == "mouse") "Allen Developing Mouse Brain Atlas (ISH)" else
               "BrainSpan RNA-seq (region x age, with donor counts)",
             "KnockTF / GPSAdb via genReg()",
             "PubMed via getPubmed(evidence = TRUE)"),
    precheck = c(status_line(result$tables$status_self), "needs your table",
                 status_line(result$tables$status_other), "planned (not yet in plans)", "planned (not yet in plans)"),
    supports = c("Order of timing and region-level signal in normal development",
                 "Direction and significance in your samples",
                 "Whether direction agrees across species",
                 "Candidate regulators reported in other systems",
                 "Comparable studies and experimental designs"),
    limits = c("Cell type of origin; your experimental condition",
               "Genes absent from your table were not tested",
               "Direct evidence about your species or samples",
               "Regulation in your system",
               "Reliability of published conclusions without reading them"),
    stringsAsFactors = FALSE)
  result$choices <- choices
  result$choice_plans <- list(
    `1` = askTemplateDev(genes, org, plan$id, "dev", "explore"),
    `2` = askTemplateOwn(genes, plan$id),
    `3` = askTemplateDev(counterpart, other, plan$id, "counterpart",
                         "counterpart by gene symbol; verify orthology"))
  unmapped <- setdiff(genes, mapped)
  result$statements <- c(
    paste0(length(mapped), " of ", length(genes), " genes map to ", org, " Entrez IDs."),
    if (length(unmapped)) paste0("Not mapped: ", paste(unmapped, collapse = ", "), "."))
  result$cautions <- c(
    if (length(genes) < 10L) paste0("Only ", length(genes), " genes: enrichment analysis is not advised. ",
                                    "Most gene sets need at least 10 members; use a full differential gene list with genORA()."),
    paste0("Species ", org, " is ", plan$slots$org$origin, ". Change it with editPlan(plan, org = \"", other, "\")."))
  result$next_steps <- "Pick a question with choosePlan(x, <choice>), then runPlan() the plan it returns."
  result
}

#' Turn an exploration choice into a plan
#'
#' After running an exploration plan for a gene list, pick one of the listed
#' research questions and get the analysis plan for it.
#' @param x A result of \code{runPlan()} for an exploration plan.
#' @param choice The number shown in \code{x$choices}.
#' @param data For the own-data choice, the path to your table. It is read
#'   on this computer only.
#' @param gene_col Optional name of the gene column in \code{data}. Common
#'   names are detected.
#' @return A plan to inspect, edit or run with \code{runPlan()}.
#' @seealso \code{\link{runPlan}()}
#' @examples
#' \donttest{
#' p <- readPlan(system.file("extdata", "plans", "explore-opc-mouse.json", package = "genekitr"))
#' x <- runPlan(p)
#' x
#' p1 <- choosePlan(x, 1)
#' runPlan(p1)
#' }
#' @export
choosePlan <- function(x, choice, data = NULL, gene_col = NULL) {
  if (!inherits(x, "gk_result") || is.null(x$choices)) {
    stop("Supply the result of runPlan() for an exploration plan.", call. = FALSE)
  }
  plan <- x$choice_plans[[as.character(choice)]]
  if (is.null(plan)) {
    row <- x$choices[x$choices$choice == choice, , drop = FALSE]
    if (nrow(row)) stop("Choice ", choice, " is ", row$precheck, ".", call. = FALSE)
    stop("Choose one of: ", paste(names(x$choice_plans), collapse = ", "), ".", call. = FALSE)
  }
  if (identical(plan$task, "own_table")) {
    if (is.null(data)) stop("Supply data = the path to your table. It is read on this computer only.", call. = FALSE)
    if (!file.exists(data)) stop("'", data, "' was not found.", call. = FALSE)
    columns <- names(utils::read.csv(data, nrows = 1L, check.names = FALSE))
    if (is.null(gene_col)) {
      known <- c("gene", "gene_id", "symbol", "gene_symbol", "Gene", "SYMBOL", "GeneSymbol", "gene_name")
      gene_col <- intersect(known, columns)
      if (length(gene_col) != 1L) {
        stop("Which column holds the gene names? Columns: ", paste(columns, collapse = ", "),
             ". Use gene_col = \"<column>\".", call. = FALSE)
      }
      plan$slots$gene_col <- list(value = gene_col, origin = "detected")
    } else {
      if (!gene_col %in% columns) stop("'", gene_col, "' is not a column of the table.", call. = FALSE)
      plan$slots$gene_col <- list(value = gene_col, origin = "user")
    }
    plan$inputs$table <- list(path = normalizePath(data),
                              sha256 = digest::digest(data, file = TRUE, algo = "sha256"))
  }
  askStopIfInvalid(plan)
  plan
}

#' Compare results of related plans
#'
#' Put correlation estimates from several results side by side and show where
#' their samples, denominators and data versions differ.
#' @param ... Results from \code{runPlan()}, optionally named.
#' @return A \code{gk_comparison} list with \code{estimates},
#'   \code{samples} (shared and unique samples when two estimates are
#'   compared), \code{versions} and \code{notes}.
#' @details Estimates on different sample sets are not directly comparable.
#'   When the pairs differ, use a plan with a \code{complete} step over both
#'   measurement columns to recompute both estimates on the shared samples.
#' @seealso \code{\link{editPlan}()}, \code{\link{runPlan}()}
#' @export
compareResults <- function(...) {
  results <- list(...)
  if (!length(results) || !all(vapply(results, inherits, logical(1), "gk_result"))) {
    stop("Supply results from runPlan().", call. = FALSE)
  }
  estimates <- list()
  sets <- list()
  for (r in results) {
    cors <- Filter(askIsCor, r$tables)
    for (name in names(cors)) {
      s <- askCorRows(r, name)
      s <- cbind(plan = r$plan$id, step = name, s[intersect(c("group", "x", "y", "estimate", "lower", "upper",
                                                               "p", "pairs", "excluded"), names(s))])
      estimates[[length(estimates) + 1L]] <- s
      step <- Filter(function(st) identical(st$id, name), r$plan$steps)[[1]]
      ref <- step$args$data$step
      data <- r$tables[[ref]]
      if (nrow(s) == 1L && is.data.frame(data) && "sample" %in% names(data)) {
        ok <- is.finite(data[[s$x]]) & is.finite(data[[s$y]])
        sets[[paste(r$plan$id, name, sep = ":")]] <- unique(data$sample[ok])
      }
    }
  }
  estimates <- askBind(estimates)
  notes <- character()
  samples <- NULL
  if (length(sets) == 2L) {
    a <- sets[[1]]
    b <- sets[[2]]
    samples <- data.frame(result = names(sets), pairs = c(length(a), length(b)),
                          shared = length(intersect(a, b)),
                          only_here = c(length(setdiff(a, b)), length(setdiff(b, a))), stringsAsFactors = FALSE)
    if (!setequal(a, b)) {
      notes <- c(notes, paste0("The estimates use different samples (", length(a), " vs ", length(b), " pairs, ",
                               length(intersect(a, b)), " shared). Recompute both on the shared samples with a ",
                               "plan that adds a 'complete' step over both columns."))
    }
  }
  if (!is.null(estimates) && length(unique(estimates$x)) > 1L) {
    notes <- c(notes, "Different measurement columns were compared. Report whether each was chosen in advance.")
  }
  versions <- askBind(lapply(results, function(r) if (NROW(r$versions)) cbind(plan = r$plan$id, r$versions)))
  if (NROW(versions)) {
    by_call <- split(versions, versions$call)
    for (v in by_call) {
      if (length(unique(v$imported[!is.na(v$imported)])) > 1L) {
        notes <- c(notes, paste0(v$call[1], " results come from different source imports: ",
                                 paste(unique(v$imported), collapse = ", "), "."))
      }
    }
  }
  structure(list(estimates = estimates, samples = samples, versions = versions, notes = notes),
            class = "gk_comparison")
}

#' @export
print.gk_comparison <- function(x, ...) {
  if (NROW(x$estimates)) {
    cat("Estimates\n")
    print(x$estimates, row.names = FALSE)
  }
  if (NROW(x$samples)) {
    cat("\nSamples\n")
    print(x$samples, row.names = FALSE)
  }
  if (length(x$notes)) cat("\n", paste0("! ", x$notes, "\n"), sep = "")
  invisible(x)
}
