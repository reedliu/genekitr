# The current genAsk() project: the last result, plan or question in this R
# session, and projects saved on this computer.

askSession <- new.env(parent = emptyenv())

askSessionOn <- function() isTRUE(getOption("genekitr.ask_session", TRUE))

askSessionLang <- function() askOr(askSession$lang, "zh")

askRemember <- function(x, question, lang) {
  if (!askSessionOn() || is.null(x)) return(invisible(x))
  askSession$current <- x
  askSession$lang <- lang
  if (inherits(x, "gk_result")) {
    askSession$result <- x
    askSession$plans <- c(askSession$plans, list(x$plan))
  }
  entry <- list(time = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), question = question,
                kind = class(x)[1],
                id = if (inherits(x, "gk_result")) x$plan$id else if (inherits(x, "gk_plan")) x$id else NA_character_,
                reply = if (inherits(x, "gk_result") && !is.null(x$answer)) x$answer$text else
                  if (inherits(x, "gk_question")) x$text else "")
  askSession$history <- c(askSession$history, list(entry))
  invisible(x)
}

askProjectDir <- function() {
  getOption("genekitr.ask_dir", file.path(tools::R_user_dir("genekitr", "data"), "ask-projects"))
}

# Requests about the project itself are handled without the model.
askCommand <- function(question) {
  q <- tolower(trimws(question))
  if (grepl("\u63a5\u7740\u4e0a\u6b21|\u7ee7\u7eed\u4e0a\u6b21|\u4e0a\u6b21\u7684(\u9879\u76ee|\u5206\u6790)|\u627e\u56de|\u6062\u590d(\u9879\u76ee|\u4e0a\u6b21)|^resume|continue (from )?(where|the last|last|my last)|pick up where|last (project|session)", q)) {
    return("resume")
  }
  if (grepl("(\u5217\u51fa|\u67e5\u770b|\u6709\u54ea\u4e9b).*\u9879\u76ee|^list (my )?(saved )?projects", q)) return("list")
  if (grepl("^(\u8bf7)?(\u5e2e\u6211)?(\u4fdd\u5b58|\u5b58\u6863|\u5b58\u4e00\u4e0b)|^save\\b", q)) return("save")
  if (grepl("^(\u8fd0\u884c|\u6267\u884c|\u8dd1\u4e00\u4e0b|\u5f00\u59cb\u8fd0\u884c|\u5f00\u59cb\u5427|run|run it|go|go ahead|execute)[!\uff01\u3002. ]*$", q)) return("run")
  ""
}

askProjectName <- function(question, x) {
  hit <- regmatches(question, regexec("(?:\u4fdd\u5b58\u4e3a|\u5b58\u4e3a|\u540d\u4e3a|\u53eb\u505a|save (?:it |this )?as|named?)\\s*[\u300c\"']?([A-Za-z0-9_.\u4e00-\u9fff-]+)", question,
                                      perl = TRUE, ignore.case = TRUE))[[1]]
  if (length(hit) == 2L && nzchar(hit[2])) return(hit[2])
  # A resumed or saved project keeps its name.
  if (!is.null(askSession$project)) return(askSession$project)
  plan <- if (inherits(x, "gk_result")) x$plan else if (inherits(x, "gk_plan")) x else x$state$base_plan
  genes <- if (!is.null(plan)) paste(utils::head(plan$slots$genes$value, 3L), collapse = "-") else "genask"
  paste0(gsub("[^A-Za-z0-9_.-]", "", genes), "-", format(Sys.Date()))
}

# What a saved project keeps. By default: the confirmed plans, the data
# sources and versions, the rerun script and references to files on this
# computer. The chat and the data tables are kept only when the request asks
# for them ("\u4fdd\u5b58\u9879\u76ee\uff0c\u5305\u62ec\u804a\u5929\u8bb0\u5f55\u548c\u6570\u636e\u8868").
askSaveScope <- function(question, name) {
  q <- gsub(name, "", question, fixed = TRUE)
  asked <- function(pattern) {
    hit <- regmatches(q, regexpr(pattern, q, ignore.case = TRUE, perl = TRUE))
    length(hit) == 1L && !askNegated(q, hit)
  }
  list(history = asked("\u804a\u5929\u8bb0\u5f55|\u5bf9\u8bdd\u8bb0\u5f55|\u5bf9\u8bdd|\u804a\u5929|\u5386\u53f2\u8bb0\u5f55|\\bhistory\\b|\\bchat\\b|conversation"),
       data = asked("\u6570\u636e\u8868|\u4e0a\u6e38\u6570\u636e|\u539f\u59cb\u6570\u636e|\u5b8c\u6574\u6570\u636e|\u5168\u90e8\u6570\u636e|\\btables?\\b|\\bdata\\b"))
}

askConfirmedPlans <- function() {
  plans <- askSession$plans
  ids <- vapply(plans, function(p) askOr(p$id, ""), character(1))
  plans[!duplicated(ids, fromLast = TRUE)]
}

# Without the chat, saved plans leave out the request wording, as writePlan() does.
askDropQuestion <- function(x) {
  if (inherits(x, "gk_plan")) x$question <- NULL
  if (inherits(x, "gk_question")) {
    x$state$question <- NULL
    if (is.list(x$options$value)) x$options$value <- lapply(x$options$value, askDropQuestion)
  }
  x
}

askSave <- function(question, lang) {
  zh <- lang == "zh"
  x <- askSession$current
  if (is.null(x)) {
    message(if (zh) "\u5f53\u524d\u8fd8\u6ca1\u6709\u53ef\u4fdd\u5b58\u7684\u5206\u6790\u3002" else "There is no analysis to save yet.")
    return(invisible(NULL))
  }
  name <- askProjectName(question, x)
  scope <- askSaveScope(question, name)
  root <- askProjectDir()
  folder <- file.path(root, name)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  last <- askSession$result
  # An open question or an unrun plan is kept without the data it was built on.
  pending <- if (!inherits(x, "gk_result")) x
  if (inherits(pending, "gk_question")) pending$state$base_result <- NULL
  inputs <- if (!is.null(last)) last$inputs
  plan <- if (!is.null(last)) last$plan
  plans <- askConfirmedPlans()
  if (!scope$history) {
    plan <- askDropQuestion(plan)
    plans <- lapply(plans, askDropQuestion)
    pending <- askDropQuestion(pending)
  }
  project <- list(
    format = 2L, name = name, saved = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    genekitr = as.character(utils::packageVersion("genekitr")), lang = lang,
    scope = c("plans", "sources", "script", "local references", if (scope$history) "history", if (scope$data) "data"),
    plan = plan, plans = plans, pending = pending,
    sources = if (!is.null(last)) last$versions, requests = if (!is.null(last)) last$requests,
    code = if (!is.null(last)) last$code,
    local = list(frozen = if (!is.null(last)) last$frozen,
                 inputs = if (is.data.frame(inputs) && nrow(inputs)) inputs[, intersect(c("step", "path", "sha256"), names(inputs)), drop = FALSE]),
    history = if (scope$history) askSession$history,
    result = if (scope$data) last)
  saveRDS(project, file.path(folder, "project.rds"))
  if (!is.null(last)) {
    writePlan(last$plan, file.path(folder, "plan.json"))
    writeLines(last$code, file.path(folder, "script.R"), useBytes = TRUE)
    if (is.data.frame(last$versions)) utils::write.csv(last$versions, file.path(folder, "sources.csv"), row.names = FALSE)
  }
  # A narrower save removes files a broader save of the same project wrote earlier.
  if (scope$history) {
    notes <- vapply(askSession$history, function(h) {
      paste0("- ", h$time, "  ", h$question, if (nzchar(h$reply)) paste0("\n  ", gsub("\n", " ", h$reply)) else "")
    }, character(1))
    writeLines(c(paste0("# ", name), "", notes), file.path(folder, "history.md"), useBytes = TRUE)
  } else unlink(file.path(folder, "history.md"))
  writeLines(name, file.path(root, "latest"), useBytes = TRUE)
  askSession$project <- name
  kept <- if (zh) c("\u5df2\u786e\u8ba4\u7684\u8ba1\u5212", "\u6570\u636e\u6765\u6e90\u548c\u7248\u672c", "\u590d\u8dd1\u811a\u672c", if (!is.null(project$local$frozen) || !is.null(project$local$inputs)) "\u672c\u673a\u6587\u4ef6\u5f15\u7528",
                    if (scope$history) "\u804a\u5929\u8bb0\u5f55", if (scope$data) "\u6570\u636e\u8868") else
    c("the confirmed plans", "data sources and versions", "the rerun script",
      if (!is.null(project$local$frozen) || !is.null(project$local$inputs)) "references to local files",
      if (scope$history) "the chat", if (scope$data) "the data tables")
  left <- if (zh) c(if (!scope$history) "\u804a\u5929\u8bb0\u5f55", if (!scope$data) "\u6570\u636e\u8868") else
    c(if (!scope$history) "the chat", if (!scope$data) "the data tables")
  cat(if (zh) sprintf("\u5df2\u4fdd\u5b58\u9879\u76ee\u300c%s\u300d\u5230 %s\uff08\u4ec5\u4fdd\u5b58\u5728\u672c\u673a\uff09\uff1a%s\u3002", name, folder, paste(kept, collapse = "\u3001")) else
    sprintf("Saved project '%s' to %s (on this computer only): %s.", name, folder, askJoin(kept, "en")),
    if (length(left)) {
      if (zh) sprintf("%s\u672a\u4fdd\u5b58\uff0c\u9700\u8981\u65f6\u53ef\u8bf4\u300c\u4fdd\u5b58\u9879\u76ee\uff0c\u5305\u62ec\u804a\u5929\u8bb0\u5f55\u548c\u6570\u636e\u8868\u300d\u3002", paste(left, collapse = "\u548c")) else
        sprintf(" Not saved: %s; to keep them, say \"save the project with the chat and data tables\".", askJoin(left, "en"))
    },
    if (zh) "\u91cd\u5f00 R \u540e\u8f93\u5165 genAsk(\"\u63a5\u7740\u4e0a\u6b21\u505a\") \u5373\u53ef\u7ee7\u7eed\u3002\n" else
      " After restarting R, genAsk(\"continue where I left off\") picks it up.\n", sep = "")
  invisible(folder)
}

askProjects <- function() {
  root <- askProjectDir()
  if (!dir.exists(root)) return(character())
  folders <- list.dirs(root, recursive = FALSE, full.names = FALSE)
  folders[file.exists(file.path(root, folders, "project.rds"))]
}

askListProjects <- function(lang) {
  names <- askProjects()
  zh <- lang == "zh"
  if (!length(names)) {
    cat(if (zh) "\u8fd8\u6ca1\u6709\u4fdd\u5b58\u7684\u9879\u76ee\u3002\n" else "No saved projects yet.\n")
  } else {
    cat(if (zh) "\u5df2\u4fdd\u5b58\u7684\u9879\u76ee\uff1a\n" else "Saved projects:\n", paste0("  - ", names, "\n"), sep = "")
  }
  invisible(names)
}

askResume <- function(question, lang) {
  zh <- lang == "zh"
  names <- askProjects()
  root <- askProjectDir()
  named <- names[vapply(names, function(n) grepl(n, question, fixed = TRUE), logical(1))]
  latest <- file.path(root, "latest")
  name <- if (length(named)) named[which.max(nchar(named))] else if (file.exists(latest)) readLines(latest, n = 1L, warn = FALSE) else ""
  if (!nzchar(name) || !name %in% names) {
    message(if (zh) "\u6ca1\u6709\u627e\u5230\u4fdd\u5b58\u7684\u9879\u76ee\u3002\u5148\u7528 genAsk(\"\u4fdd\u5b58\") \u4fdd\u5b58\u5f53\u524d\u5206\u6790\u3002" else
      "No saved project found. Save the current analysis with genAsk(\"save\") first.")
    return(invisible(NULL))
  }
  project <- readRDS(file.path(root, name, "project.rds"))
  if (askOr(project$format, 1L) < 2L) return(askResumeFull(project, name, zh))
  result <- project$result
  if (is.null(result) && !is.null(project$plan)) {
    # The data tables were not saved: read them again from the recorded sources.
    frozen <- project$local$frozen
    use_frozen <- !is.null(frozen) && file.exists(file.path(frozen, "manifest.json"))
    message(if (zh) {
      if (use_frozen) paste0("\u9879\u76ee\u672a\u4fdd\u5b58\u6570\u636e\u8868\uff0c\u6b63\u5728\u6309\u4fdd\u5b58\u7684\u8ba1\u5212\u4ece\u51bb\u7ed3\u526f\u672c ", frozen, " \u91cd\u65b0\u8bfb\u53d6\u2026\u2026") else
        "\u9879\u76ee\u672a\u4fdd\u5b58\u6570\u636e\u8868\uff0c\u6b63\u5728\u6309\u4fdd\u5b58\u7684\u8ba1\u5212\u4ece\u6570\u636e\u6765\u6e90\u91cd\u65b0\u8bfb\u53d6\u2026\u2026"
    } else {
      if (use_frozen) paste0("The data tables were not saved; reading them again from the frozen copy at ", frozen, " ...") else
        "The data tables were not saved; reading them again from the sources with the saved plan ..."
    })
    result <- askRunPlan(project$plan, frozen = if (use_frozen) frozen)
    result$answer <- askCompose(result, project$lang)
    result$resumed_from <- askResumeDiff(project$sources, result$versions)
  }
  current <- askOr(project$pending, result)
  if (inherits(current, "gk_question")) current$state$base_result <- result
  askSession$current <- current
  askSession$result <- result
  askSession$history <- askOr(project$history, list())
  askSession$plans <- project$plans
  askSession$lang <- project$lang
  askSession$project <- name
  # The request wording is kept only when the chat was saved; otherwise the plan title is shown.
  request <- project$plan$question
  last <- if (!is.null(request)) {
    if (zh) paste0("\u6700\u8fd1\u7684\u8bf7\u6c42\uff1a", request) else paste0("Last request: ", request)
  } else if (!is.null(project$plan)) {
    if (zh) paste0("\u6700\u8fd1\u7684\u8ba1\u5212\uff1a", project$plan$title) else paste0("Last plan: ", project$plan$title)
  } else ""
  cat(if (zh) sprintf("\u5df2\u627e\u56de\u9879\u76ee\u300c%s\u300d\uff08\u4fdd\u5b58\u4e8e %s\uff0c%d \u4e2a\u5df2\u786e\u8ba4\u7684\u8ba1\u5212\uff09\u3002%s\n", name, project$saved,
                      length(project$plans), last) else
    sprintf("Resumed project '%s' (saved %s, %d confirmed plans). %s\n", name, project$saved,
            length(project$plans), last))
  changed <- result$resumed_from
  if (length(changed)) {
    cat(if (zh) sprintf("\u6ce8\u610f\uff1a%s \u7684\u6570\u636e\u4e0e\u4fdd\u5b58\u65f6\u4e0d\u540c\uff0c\u4ee5\u4e0b\u7ed3\u679c\u6309\u65b0\u8bfb\u53d6\u7684\u6570\u636e\u7ed9\u51fa\u3002\n", paste(changed, collapse = "\u3001")) else
      sprintf("Note: the data for %s differ from the saved run; the result below uses the data read now.\n",
              paste(changed, collapse = ", ")))
  } else if (is.null(project$result) && !is.null(result)) {
    cat(if (zh) "\u91cd\u65b0\u8bfb\u53d6\u7684\u6570\u636e\u4e0e\u4fdd\u5b58\u65f6\u7684\u6307\u7eb9\u4e00\u81f4\u3002\n" else "The data read again match the saved fingerprints.\n")
  }
  cat("\n")
  if (!is.null(current)) print(current)
  invisible(current)
}

# Steps whose data fingerprint differs from the one saved with the project.
askResumeDiff <- function(saved, now) {
  if (!is.data.frame(saved) || !is.data.frame(now) || !"fingerprint" %in% names(saved)) return(character())
  both <- merge(saved[, c("step", "fingerprint")], now[, c("step", "fingerprint")], by = "step")
  both$step[!is.na(both$fingerprint.x) & !is.na(both$fingerprint.y) & both$fingerprint.x != both$fingerprint.y]
}

# Projects saved by earlier versions kept the whole session.
askResumeFull <- function(project, name, zh) {
  askSession$current <- project$current
  askSession$result <- project$result
  askSession$history <- project$history
  askSession$lang <- project$lang
  askSession$project <- name
  # The last step that was a request rather than a short reply such as "1".
  asked <- Filter(function(h) nchar(h$question) > 3L && !nzchar(askCommand(h$question)), project$history)
  last <- if (length(asked)) asked[[length(asked)]] else project$history[[length(project$history)]]
  cat(if (zh) sprintf("\u5df2\u627e\u56de\u9879\u76ee\u300c%s\u300d\uff08\u4fdd\u5b58\u4e8e %s\uff0c\u5171 %d \u6b65\uff09\u3002\u6700\u8fd1\u7684\u8bf7\u6c42\uff1a%s\n\n", name, project$saved,
                      length(project$history), last$question) else
    sprintf("Resumed project '%s' (saved %s, %d steps). Last request: %s\n\n", name, project$saved,
            length(project$history), last$question))
  if (!is.null(project$current)) print(project$current)
  invisible(project$current)
}
