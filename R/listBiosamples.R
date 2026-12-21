#' List available tissues and cell types
#'
#' Find labels for expression, eQTL, binding, perturbation and region queries.
#' @param query Optional name or name fragment, such as \code{"liver"} or
#'   \code{"T cell"}. Omit to list all names for the selected source.
#' @param source Use \code{"gtex"}, \code{"fetal"}, \code{"immune"},
#'   \code{"cell"}, \code{"dice"}, or \code{"dev"} for expression atlases.
#'   Use \code{"qtl"} for eQTLs, \code{"bind"} for ChIP-Atlas, or
#'   \code{"reg"} for perturbations of a regulator, or \code{"region"} for
#'   available genomic region tracks and developmental stages.
#'   Use \code{"prot"} for protein tissues and disease comparisons.
#'   With a search and no source, check expression, eQTL and protein catalogs.
#'   Supply a vector of sources or use \code{"all"} for a wider search.
#' @param org Species, \code{"human"} or \code{"mouse"}.
#' @param id Regulator symbol for \code{"bind"} or \code{"reg"}. For mouse
#'   \code{"dev"}, supply a gene to list regions measured for it.
#' @param window ChIP-Atlas TSS window in kb, one of 1, 5 or 10.
#' @param condition With \code{source = "prot"}, choose \code{"normal"} for
#'   the tissue reference or \code{"disease"} for published comparisons.
#' @param details Add species, assay, known stage and condition, and a copyable
#'   call. Cross-source searches include these fields automatically.
#' @return A data frame with the label (\code{name}), sample type and source.
#'   Fetal atlas cell rows identify their organ. Region results identify
#'   which argument to use. Mouse region rows include stages and ENCODE
#'   accessions. Close spellings return
#'   suggestions with a message. Some atlases download their reference on first use.
#'   A cross-source search adds \code{call} with an example and \code{status}
#'   for lookup failures. Available names describe catalog coverage. Use the
#'   returned \code{name} in the analysis function or copy the example from
#'   \code{call}. The \code{argument} column for region tracks identifies whether
#'   to supply the label as \code{region} or \code{cell}.
#' @seealso \code{\link{genExpr}()}, \code{\link{genQtl}()},
#'   \code{\link{genBind}()}, \code{\link{genReg}()}\cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#listbiosamples}{Online function guide}
#' @examples
#' \donttest{
#' listBiosamples("liver")
#' listBiosamples("brain", source = "qtl")
#' listBiosamples("T cell", source = "immune")
#' }
#' @export
listBiosamples <- function(query = NULL, source = "gtex", org = c("human", "mouse"),
                           id = NULL, window = 1, condition = NULL, details = FALSE) {
  org <- match.arg(org)
  if (!is.logical(details) || length(details) != 1L || is.na(details)) {
    stop("Set 'details' to TRUE or FALSE.", call. = FALSE)
  }
  choices <- c("gtex", "fetal", "immune", "cell", "dice", "dev", "qtl", "bind", "reg", "region", "prot")
  mouse <- c("immune", "dev", "qtl", "bind", "reg", "region", "prot")
  if (!is.null(query) && (!is.character(query) || !length(query) || !is.null(dim(query)) ||
                         anyNA(query) || any(!nzchar(trimws(query))))) {
    stop("Supply a tissue or cell name in 'query'.", call. = FALSE)
  }
  condition <- biosampleConditions(condition)
  if (missing(source) && !is.null(query)) {
    source <- c(if (org == "human") "gtex" else "immune", "qtl", "prot")
    if (details && is.null(condition)) {
      source <- unique(c(source, "region", if (org == "human") c("dev", "fetal") else if (length(id)) "dev"))
    }
    if (!is.null(condition)) source <- "prot"
  }
  if (missing(source) && is.null(query) && org == "mouse") source <- "immune"
  if (identical(source, "all")) {
    source <- if (org == "mouse") mouse else choices
    if (is.null(id)) source <- setdiff(source, c("bind", "reg", if (org == "mouse") "dev"))
  }
  if (length(source) > 1L) {
    sources <- unique(match.arg(source, choices, several.ok = TRUE))
    if (org == "mouse" && any(!sources %in% mouse)) {
      stop("Choose sources with mouse data.", call. = FALSE)
    }
    if (!is.null(condition) && (!"prot" %in% sources || any(!condition %in% c("normal", "disease")))) {
      stop("Use 'condition' with source = 'prot' and choose 'normal' or 'disease'.", call. = FALSE)
    }
    return(dplyr::bind_rows(lapply(sources, function(one) {
      groups <- if (one == "prot") condition %||% c("normal", "disease") else list(NULL)
      dplyr::bind_rows(lapply(groups, function(group) {
        tryCatch({
          listBiosamples(query, one, org, id, window, group, details = TRUE)
        }, error = function(e) {
          biosampleDetails(data.frame(name = NA_character_, type = NA_character_, source = one,
            condition = group %||% NA_character_, status = "Unavailable",
            call = NA_character_, message = conditionMessage(e)), one, org)
        })
      }))
    })))
  }
  source <- match.arg(source, choices)
  if (!is.null(condition) && source != "prot") {
    stop("Use 'condition' with source = 'prot'.", call. = FALSE)
  }
  if (org == "mouse" && !source %in% mouse) {
    stop("For mouse, choose 'immune', 'dev', 'qtl', 'bind', 'reg', 'region' or 'prot'.", call. = FALSE)
  }
  table <- switch(source,
    qtl = biosampleRows(suppressMessages(genQtl(org = org))$tissue, "tissue", source),
    bind = biosampleRows(genBind(id, species = org, window = window)$cell, "biosample", source),
    reg = biosampleRows(regBiosamples(id, org), "biosample", source),
    prot = protBiosamples(org, condition),
    region = if (org == "human")
      transform(biosampleRows("OPC", "cell type", "Published PLAC-seq study"),
                argument = "cell", tissue = "fetal neocortex") else
      data.frame(name = "forebrain", type = "bulk tissue", source = "ENCODE", argument = "region",
                 regionForebrainCatalog(), row.names = NULL),
    exprBiosamples(source, org, id)
  )
  if (!is.null(query)) {
    terms <- intersect(c("name", "tissue", "stage", "study", "comparison"), names(table))
    terms <- lapply(table[terms], function(x) ifelse(is.na(x), "", as.character(x)))
    keys <- biosampleKey(do.call(paste, terms))
    labels <- unique(table$name)
    matches <- lapply(query, function(value) {
      key <- biosampleKey(value)
      aliases <- switch(key,
        "\u8111" = , brain = c("brain", "cerebr", "cortex", "cortical", "hippocamp", "amygdal", "striat", "thalam"),
        "\u809d" = c("liver", "hepatic"), key)
      found <- if (nzchar(key)) which(Reduce("|", lapply(aliases, grepl, x = keys, fixed = TRUE))) else integer()
      if (length(found)) return(found)
      suggestions <- biosampleSuggestions(key, labels, biosampleKey(labels))
      if (length(suggestions)) message("Showing close names for ", sQuote(value), ".")
      which(table$name %in% suggestions)
    })
    table <- table[unique(unlist(matches)), , drop = FALSE]
  }
  rownames(table) <- NULL
  if (details) table <- biosampleDetails(biosampleCalls(table, source, org, id, window), source, org)
  table
}

biosampleDetails <- function(rows, source, org) {
  rows$species <- rep(org, nrow(rows))
  assay <- switch(source, qtl = "eQTL", bind = "TF binding", reg = "Perturbation RNA",
    prot = "Protein", region = if (org == "mouse") "ATAC" else "ATAC / methylation / chromatin contact",
    "RNA")
  rows$assay <- rep(assay, nrow(rows))
  default_stage <- switch(source,
    fetal = "Fetal", dev = "Multiple developmental stages",
    region = if (org == "human") "Midgestation" else NA_character_,
    gtex = "Adult", qtl = if (org == "human") "Adult" else NA_character_, NA_character_)
  default_condition <- switch(source, gtex = "normal", fetal = "normal", dev = "normal",
    qtl = if (org == "human") "normal" else NA_character_,
    region = "normal", NA_character_)
  if (is.null(rows$stage)) rows$stage <- rep(default_stage, nrow(rows))
  if (is.null(rows$condition)) rows$condition <- rep(default_condition, nrow(rows))
  front <- c("name", "species", "type", "assay", "stage", "condition", "source")
  rows[c(front, setdiff(names(rows), front))]
}

biosampleCalls <- function(rows, source, org, id, window) {
  if (!nrow(rows)) {
    rows$call <- character()
    rows$status <- character()
    return(rows)
  }
  quote <- function(x) encodeString(as.character(x), quote = '"')
  gene <- quote(if (length(id)) id[1L] else "YOUR_GENE")
  species <- paste0(", org = ", quote(org))
  rows$call <- vapply(seq_len(nrow(rows)), function(i) {
    name <- quote(rows$name[i])
    if (source == "qtl") return(paste0("genQtl(", gene, ", tissue = ", name, species, ")"))
    if (source == "prot") {
      args <- if (rows$condition[i] == "normal") ', study = "normal"' else
        paste0(", study = ", quote(rows$study[i]), ', output = "contrast"')
      return(paste0("genProt(", gene, args, ", tissue = ", name, species, ")"))
    }
    if (source == "region") {
      stage <- if (length(rows$stage) && !is.na(rows$stage[i])) paste0(", stage = ", quote(rows$stage[i]))
      return(paste0("genRegion(", gene, ", ", rows$argument[i], " = ", name, stage, species, ")"))
    }
    if (source == "bind") return(paste0("genBind(", gene, ", cell = ", name, ", window = ", window, species, ")"))
    if (source == "reg") return(paste0("genReg(", gene, ", cell = ", name, species, ")"))
    filter <- if (rows$type[i] == "cell") "cell" else "tissue"
    organ <- if (source == "fetal" && filter == "cell") paste0(", tissue = ", quote(rows$tissue[i]))
    paste0("genExpr(", gene, ", atlas = ", quote(source), ", ", filter, " = ", name, organ, species, ")")
  }, character(1L))
  rows$status <- "Catalog match"
  rows
}

protBiosamples <- function(org, condition) {
  condition <- biosampleConditions(condition) %||% c("normal", "disease")
  if (length(setdiff(condition, c("normal", "disease")))) {
    stop("For protein biosamples, choose 'normal' or 'disease'.", call. = FALSE)
  }
  normal <- if ("normal" %in% condition)
    transform(biosampleRows(protNormalAtlas(org)$tissues, "tissue", "prot"), condition = "normal")
  disease <- if ("disease" %in% condition) {
    rows <- protContrast(NULL, NULL, org, NULL)
    data.frame(name = rows$tissue, type = "tissue", source = "prot", condition = "disease",
               study = rows$study, comparison = rows$comparison, accession = rows$accession)
  }
  dplyr::bind_rows(normal, disease)
}

biosampleRows <- function(labels, type, source) {
  labels <- sort(unique(labels[!is.na(labels) & nzchar(trimws(labels))]))
  data.frame(name = labels, type = rep(type, length(labels)), source = rep(source, length(labels)))
}

biosampleKey <- function(x) {
  gsub("[[:space:]_]+|(?<=[[:alnum:]])-(?=[[:alnum:]])", "", tolower(trimws(x)), perl = TRUE)
}

biosampleSuggestions <- function(query, labels, keys, short_keys = keys) {
  if (nchar(query) < 3L || !length(labels)) return(character())
  distance <- pmin(utils::adist(query, keys), utils::adist(query, short_keys))
  close <- which(distance <= min(2L, nchar(query) %/% 2L))
  labels[utils::head(close[order(distance[close], labels[close])], 5L)]
}

biosampleMatch <- function(input, labels, context, guide, ids = labels, aliases = NULL,
                           key = biosampleKey, strict = TRUE, short_keys = key(labels)) {
  keep <- !is.na(labels) & nzchar(trimws(labels)) & !duplicated(labels)
  ids <- ids[keep]
  short_keys <- short_keys[keep]
  labels <- labels[keep]
  label_keys <- key(labels)
  id_keys <- key(ids)
  literal_labels <- tolower(labels)
  literal_ids <- tolower(ids)
  results <- rep(NA_character_, length(input))
  for (i in seq_along(input)) {
    value <- input[i]
    literal <- tolower(trimws(value))
    search <- key(value)
    candidates <- which(literal_ids == literal | literal_labels == literal)
    if (!length(candidates) && nzchar(search)) {
      candidates <- which(id_keys == search | label_keys == search)
    }
    if (!length(candidates) && search %in% names(aliases)) {
      candidates <- which(labels == aliases[[search]])
    }
    if (!length(candidates) && nchar(search) >= 3L) {
      candidates <- which(grepl(search, label_keys, fixed = TRUE) | grepl(search, id_keys, fixed = TRUE))
    }
    candidates <- candidates[!duplicated(label_keys[candidates])]
    if (length(candidates) == 1L) {
      results[i] <- labels[candidates]
      if (!search %in% c(label_keys[candidates], id_keys[candidates])) {
        message(context, " matched ", sQuote(value), " to ", sQuote(results[i]), ".")
      }
      next
    }
    issue <- if (length(candidates)) {
      paste0(context, " '", value, "' matches multiple names. Choose one.\n  ",
             paste(labels[candidates], collapse = "\n  "))
    } else {
      suggestions <- biosampleSuggestions(search, labels, id_keys, short_keys)
      hint <- if (length(suggestions)) paste0(" Did you mean ", paste(suggestions, collapse = ", "), "?")
      paste0("Unknown ", context, " '", value, "'.", hint)
    }
    issue <- paste0(issue, "\nRun ", guide, " to see available names.")
    if (strict) stop(issue, call. = FALSE)
    message(issue)
  }
  results
}

exprBiosamples <- function(source, org, id) {
  if (source == "fetal") {
    groups <- names(exprBiosampleHeader("fetal", ","))[-1L]
    organ <- sub("-.*$", "", groups)
    cells <- unique(data.frame(name = sub("^[^-]+-", "", groups), type = "cell",
                               source = source, tissue = organ))
    return(dplyr::bind_rows(biosampleRows(organ, "tissue", source), cells))
  }
  if (source == "gtex") {
    return(biosampleRows(names(exprBiosampleHeader("gtex", "\t", skip = 2L))[-c(1L, 2L)], "tissue", source))
  }
  if (source == "dev") {
    labels <- if (org == "mouse") {
      exprMouseDev(exprIds(id))$group
    } else {
      con <- unz(exprArchive("dev"), "columns_metadata.csv", open = "r")
      on.exit(close(con))
      utils::read.csv(con)$structure_name
    }
    return(biosampleRows(labels, "region", source))
  }
  if (source == "dice" || org == "mouse") {
    atlas <- if (org == "mouse") "mouse_immune" else "dice"
    groups <- sub("#[0-9]+$", "", names(exprBiosampleHeader(atlas, ","))[-1L])
    return(biosampleRows(groups, "cell", source))
  }
  member <- if (source == "cell") "rna_single_cell_type.tsv" else "rna_immune_cell.tsv"
  con <- unz(exprArchive(source), member, open = "r")
  on.exit(close(con))
  header <- strsplit(readLines(con, n = 1L), "\t", fixed = TRUE)[[1L]]
  field <- match(if (source == "cell") "Cell type" else "Immune cell", header)
  if (is.na(field)) stop("The HPA cell label field has changed.", call. = FALSE)
  labels <- character()
  repeat {
    lines <- readLines(con, n = 32768L)
    if (!length(lines)) break
    labels <- union(labels, vapply(strsplit(lines, "\t", fixed = TRUE), `[`, character(1L), field))
  }
  biosampleRows(labels, "cell", source)
}

exprBiosampleHeader <- function(atlas, sep, skip = 0L) {
  # Only the header is needed to list the groups in a wide expression table.
  path <- exprArchive(atlas)
  con <- if (atlas == "dice") file(path, open = "rt") else gzfile(path, open = "rt")
  on.exit(close(con))
  utils::read.table(con, header = TRUE, nrows = 0L, skip = skip, sep = sep, check.names = FALSE)
}
