#' Explain genes and pathways in Chinese
#'
#' Use the local model selected with \code{setModel()} to summarize a gene's role or
#' what a pathway represents.
#' @param x Gene IDs, a gene table from \code{genInfo()} or \code{transId()},
#'   pathway IDs, or an ORA or GSEA result.
#' @param term Exact term IDs to explain from an enrichment result. A result
#'   containing one term can be supplied without this argument.
#' @param org Organism for gene lookup. Supply it for non-human gene queries.
#' @param geneset Optional collection from \pkg{geneset}, or a two-column
#'   table of term and gene IDs. Supply it with term IDs or with an enrichment
#'   result whose collection is unavailable.
#' @return A data frame for gene or pathway lookups, with the explanation and available
#'   source text. For an enrichment result, \code{pathways} gives the explanations,
#'   \code{evidence} gives the original statistics and \code{genes} gives the
#'   contributing genes. Read these together when interpreting a pathway.
#' @details Gene explanations use available functional annotations. GO and
#'   KEGG explanations can use public definitions or listed pathway modules.
#'   WikiPathways can use the public pathway description.
#'   Other collections use the supplied definition when available and otherwise
#'   summarize the title and available gene symbols. The \code{basis} and
#'   \code{context} columns record the material used for the explanation.
#'   Term lookup sends only public GO, KEGG or WikiPathways IDs.
#'   Evidence for enrichment comes from the input result object.
#' @seealso \code{genInfo()}, \code{transId()}, \code{setModel()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#explainbio}{Online function guide}
#' @export
#' @examples
#' \dontrun{
#' setModel()
#' explainBio(c("TP53", "BRCA1"))
#' explainBio("hsa04110")
#' }
explainBio <- function(x, term = NULL, org = "human", geneset = NULL) {
  if (!is.null(term) || isEnrichmentResult(x)) {
    return(explainEnrichedTerms(x, term, geneset))
  }
  if (is.null(geneset) && is.data.frame(x)) return(explainGeneTable(x, org))
  if ((!is.character(x) && !is.numeric(x) && !is.factor(x)) || !is.null(dim(x)) || !length(x)) {
    stop("Supply gene IDs, pathway IDs, a gene table, or an enrichment result.",
         call. = FALSE)
  }
  ids <- trimws(as.character(x))
  if (!is.null(geneset)) {
    members <- explainCollectionMembers(geneset)
    if (anyNA(ids) || any(!ids %in% members[[1L]])) {
      stop("Use exact term IDs from the supplied gene-set collection.", call. = FALSE)
    }
    return(explainTerms(ids, geneset = geneset))
  }
  pathway <- isExplainTerm(ids)
  if (any(pathway)) {
    if (any(!pathway)) stop("Supply gene and pathway IDs in separate explainBio() calls.", call. = FALSE)
    return(explainTerms(ids))
  }
  if (any(isSnpId(ids))) stop("Supply gene IDs to explain a gene.", call. = FALSE)
  explainAnnotations(explainGeneLookup(ids, org))
}

explainGeneLookup <- function(ids, org) {
  kind <- rep("symbol", length(ids))
  kind[grepl("^[0-9]+$", ids)] <- "entrezid"
  kind[grepl("^ENS[A-Z]*G[0-9]+(\\.[0-9]+)?$", toupper(ids))] <- "ensembl"
  kind[isUniProtAccession(ids) & kind == "symbol"] <- "uniprot"
  valid <- which(!is.na(ids) & nzchar(ids))
  lookup <- lapply(split(valid, kind[valid]), function(rows) {
    keys <- unique(ids[rows])
    info <- tryCatch(queryGenInfo(keys, org, TRUE, TRUE, "v38", "default", add_summary = TRUE),
                     error = function(e) {
                       if (identical(conditionMessage(e), "Wrong organism or input id has no match!")) return(NULL)
                       stop(e)
                     })
    if (is.null(info)) return(NULL)
    info$.key <- explainGeneKey(info$input_id)
    columns <- c(".key", "symbol", "entrezid", "ensembl", "gene_name", "summary", "summary_source")
    if (!"summary_source" %in% names(info)) {
      source <- attr(info, "summary_source")
      info$summary_source <- rep(if (length(source)) source else NA_character_, nrow(info))
    }
    unique(info[columns])
  })
  columns <- c("symbol", "entrezid", "ensembl", "gene_name", "summary", "summary_source")
  result <- data.frame(input_id = ids)
  for (column in columns) result[[column]] <- rep(NA_character_, length(ids))
  records <- do.call(rbind, lookup)
  if (is.null(records) || !nrow(records)) return(result)
  records <- unique(records)
  # A resolved gene can have several coordinate or Ensembl records.
  keys <- c(".key", "symbol", "entrezid")
  by_gene <- collapseMappedSummary(records, keys, c("gene_name", "summary", "summary_source"))
  ensembl <- collapseMappedSummary(records, keys, "ensembl")
  by_gene <- dplyr::left_join(by_gene, ensembl, by = keys)
  match_row <- match(explainGeneKey(ids), by_gene$.key)
  ambiguous <- duplicated(by_gene$.key) | duplicated(by_gene$.key, fromLast = TRUE)
  match_row[which(ambiguous[match_row])] <- NA_integer_
  result[columns] <- by_gene[match_row, columns, drop = FALSE]
  result
}

explainGeneKey <- function(ids) {
  sub("^(ENS[A-Z]*G[0-9]+)\\.[0-9]+$", "\\1", toupper(trimws(ids)))
}

explainGeneTable <- function(x, org) {
  ids <- rep(NA_character_, nrow(x))
  id_columns <- intersect(c("entrezid", "ensembl", "symbol", "uniprot"), names(x))
  if (!length(id_columns)) {
    stop("The gene table needs an Entrez, Ensembl, symbol, or UniProt column.", call. = FALSE)
  }
  for (column in id_columns) {
    missing <- is.na(ids) | !nzchar(trimws(ids))
    ids[missing] <- annotationText(x, column)[missing]
  }
  fields <- c("gene_name", "summary")
  if (!all(fields %in% names(x))) {
    lookup <- explainGeneLookup(ids, org)
    for (field in setdiff(c(fields, "summary_source"), names(x))) x[[field]] <- lookup[[field]]
  }
  explainAnnotations(x)
}

isExplainTerm <- function(x) {
  public_term <- grepl("^GO:[0-9]{7}$|^WP[0-9]+$", x, ignore.case = TRUE)
  token <- tolower(sub("^path:", "", x, ignore.case = TRUE))
  kegg <- grepl("^[a-z][a-z0-9]{1,4}[0-9]{5}$", token)
  if (any(kegg)) {
    codes <- c("map", "ko", "ec", "rn", geneset::kegg_org$kegg_name)
    kegg[kegg] <- sub("[0-9]{5}$", "", token[kegg]) %in% codes
  }
  public_term | kegg
}

explainTerms <- function(ids, labels = rep(NA_character_, length(ids)), geneset = NULL,
                         genes = NULL, collection = NULL) {
  rows <- Map(pathwayDefinition, ids, labels)
  result <- do.call(rbind, unname(rows))
  result$basis <- ifelse(!is.na(result$definition), "public_annotation", NA_character_)
  result$context <- rep(NA_character_, nrow(result))
  if (!is.null(geneset)) {
    members <- explainCollectionMembers(geneset)
    dictionary <- if (is.list(geneset) && !is.data.frame(geneset)) geneset$geneset_name
    if (is.data.frame(dictionary) && ncol(dictionary) >= 2L) {
      index <- match(ids, dictionary[[1L]])
      labels <- as.character(dictionary[[2L]][index])
      use_label <- (is.na(result$term_name) | result$term_name %in% ids) &
        !is.na(labels) & nzchar(labels)
      result$term_name[use_label] <- labels[use_label]
      db_description <- intersect(c("definition", "gs_description", "description"),
                                  names(dictionary)[-(1:2)])
      if (length(db_description)) {
        description <- annotationText(dictionary, db_description[1L])[index]
        supplied <- is.na(result$definition) & !is.na(description) & nzchar(trimws(description))
        result$definition[supplied] <- description[supplied]
        result$basis[supplied] <- "collection_description"
      }
    }
    if (is.null(collection) && !is.data.frame(geneset)) collection <- geneset$type
  } else {
    members <- data.frame(term_id = character(), gene_id = character())
  }
  if (is.null(genes)) genes <- data.frame(term_id = character(), gene_id = character())
  if (length(collection) && !is.na(collection[1L]) && nzchar(collection[1L])) {
    result$source[is.na(result$source)] <- as.character(collection[1L])
  }
  for (i in which(is.na(result$definition))) {
    key <- ids[i]
    label <- result$term_name[i]
    if (is.na(label) || !nzchar(trimws(label))) label <- key
    label <- gsub("_+", " ", sub("^HALLMARK_", "", label, ignore.case = TRUE))
    if (!grepl("[[:alpha:]]{3,}[[:space:]]+[[:alpha:]]{2,}|^[[:alpha:]]{4,}$", label)) next
    reported <- explanationSymbols(genes$gene_id[genes$term_id %in% key])
    member_symbols <- explanationSymbols(members[[2L]][members[[1L]] %in% key])
    result$term_name[i] <- label
    result$context[i] <- paste(c(paste("Gene set title:", label),
                                if (length(reported)) paste("Reported contributors:", toString(reported)),
                                if (length(member_symbols)) paste("Gene set member examples:", toString(member_symbols))),
                               collapse = "\n")
    result$basis[i] <- "gene_set_context"
  }
  explainAnnotations(result, fields = "definition")
}

explainCollectionMembers <- function(geneset) {
  members <- if (is.data.frame(geneset)) geneset else if (is.list(geneset)) geneset$geneset
  if (!is.data.frame(members) || ncol(members) < 2L) {
    stop("'geneset' must be a collection with term and gene ID columns.", call. = FALSE)
  }
  members
}

explanationSymbols <- function(x) {
  x <- trimws(as.character(x))
  symbol <- grepl("^[A-Za-z][A-Za-z0-9.-]*$", x) &
    !grepl("^ENS[A-Z]*[GTP][0-9]+(\\.[0-9]+)?$", toupper(x)) &
    !isUniProtAccession(x)
  utils::head(unique(x[symbol]), 10L)
}

pathwayDefinition <- function(id, label) {
  result <- data.frame(term_id = id, term_name = label, definition = NA_character_,
                       source = NA_character_)
  if (!isExplainTerm(id)) return(result)
  go <- grepl("^GO:", id, ignore.case = TRUE)
  wiki <- grepl("^WP", id, ignore.case = TRUE)
  key <- if (go || wiki) toupper(id) else tolower(sub("^path:", "", id, ignore.case = TRUE))
  url <- if (go) {
    paste0("https://www.ebi.ac.uk/QuickGO/services/ontology/go/terms/", key)
  } else if (wiki) {
    paste0("https://raw.githubusercontent.com/wikipathways/wikipathways-database/main/pathways/",
           key, "/", key, ".gpml")
  } else {
    paste0("https://rest.kegg.jp/get/", key)
  }
  text <- pathwaySourceText(url, go)
  if (is.null(text)) return(result)
  if (go) {
    entry <- tryCatch(jsonlite::fromJSON(text, simplifyVector = FALSE)$results[[1L]],
                      error = function(e) NULL)
    if (length(entry$name)) result$term_name <- entry$name
    if (length(entry$definition$text)) result$definition <- entry$definition$text
  } else if (wiki) {
    entry <- tryCatch(xml2::read_xml(charToRaw(text), options = "NONET"),
                      error = function(e) NULL)
    if (!is.null(entry)) {
      name <- xml2::xml_attr(xml2::xml_root(entry), "Name")
      if (!is.na(name) && nzchar(name)) result$term_name <- name
      comment <- xml2::xml_find_first(entry, "/*/*[local-name()='Comment' and @Source='WikiPathways-description']")
      definition <- xml2::xml_text(comment, trim = TRUE)
      if (!is.na(definition) && nzchar(definition)) result$definition <- definition
    }
  } else {
    lines <- strsplit(text, "\n", fixed = TRUE)[[1L]]
    fields <- trimws(substr(lines, 1L, 12L))
    groups <- cumsum(nzchar(fields))
    read_field <- function(field) trimws(substring(lines[groups %in% groups[fields == field]], 13L))
    label <- read_field("NAME")
    if (length(label)) result$term_name <- paste(label, collapse = " ")
    definition <- read_field("DESCRIPTION")
    if (!length(definition)) {
      modules <- sub("^[A-Za-z0-9_]+[[:space:]]+", "", read_field("MODULE"))
      modules <- sub("[[:space:]]*\\[PATH:.*$", "", modules)
      if (length(modules)) {
        definition <- paste("KEGG pathway modules:", paste(utils::head(unique(modules), 12L),
                                                           collapse = ". "))
      }
    }
    if (length(definition)) result$definition <- paste(definition, collapse = " ")
  }
  result$source <- url
  result
}

pathwaySourceText <- function(url, json = FALSE) {
  response <- tryCatch({
    handle <- curl::new_handle(connecttimeout = 4, timeout = 12)
    if (json) curl::handle_setheaders(handle, Accept = "application/json")
    curl::curl_fetch_memory(url, handle = handle)
  }, error = function(e) NULL)
  if (!is.null(response) && response$status_code == 200L) rawToChar(response$content)
}

isEnrichmentResult <- function(x) {
  inherits(x, c("enrichResult", "gseaResult")) ||
    (is.data.frame(x) && "p.adjust" %in% names(x) &&
     any(c("ID", "Description", "term_id", "GeneRatio", "NES") %in% names(x))) ||
    (is.list(x) && (is.data.frame(x$gsea_df) || is.data.frame(x$results)))
}

explainEnrichedTerms <- function(x, term, geneset = NULL) {
  if (!isEnrichmentResult(x)) stop("Supply an ORA or GSEA result to use 'term'.", call. = FALSE)
  provenance <- attr(x, "enrichment_provenance", exact = TRUE)
  if (inherits(x, c("enrichResult", "gseaResult"))) x <- as.data.frame(x)
  grouped <- is.list(x) && is.data.frame(x$results)
  table <- if (is.data.frame(x)) x else if (grouped) x$results else x$gsea_df
  if (!is.data.frame(table) || !nrow(table)) stop("Supply a nonempty ORA or GSEA result.", call. = FALSE)
  id_column <- intersect(c("term_id", "ID"), names(table))
  if (!length(id_column)) id_column <- names(table)[1L]
  id_column <- id_column[1L]
  ids <- as.character(table[[id_column]])
  if (is.factor(term)) term <- as.character(term)
  if (is.null(term) && length(unique(ids)) == 1L) term <- ids[1L]
  if (!is.character(term) || !length(term) || anyNA(term) || any(!term %in% ids)) {
    stop("Choose the exact term IDs from the enrichment result with 'term'.", call. = FALSE)
  }
  term <- unique(term)
  rows <- which(ids %in% term)
  evidence <- table[rows, , drop = FALSE]
  gsea <- "NES" %in% names(table)
  if (gsea) {
    evidence$rank_direction <- ifelse(is.na(evidence$NES), NA_character_,
                                      ifelse(evidence$NES > 0, "high ranks",
                                             ifelse(evidence$NES < 0, "low ranks", "zero NES")))
  }
  if (grouped) {
    genes <- x$drivers
    if (is.null(genes)) genes <- if (gsea) x$leading_edge else x$contributors
    if (is.data.frame(genes)) genes <- genes[genes$term_id %in% term, , drop = FALSE]
  } else {
    driver <- intersect(if (gsea) c("core_enriched_geneID", "core_enrichment") else "geneID",
                        names(evidence))
    genes <- data.frame(term_id = character(), gene_id = character())
    if (length(driver)) {
      hit <- strsplit(as.character(evidence[[driver[1L]]]), "/", fixed = TRUE)
      hit <- lapply(hit, function(values) values[!is.na(values) & nzchar(values)])
      genes <- data.frame(term_id = rep(ids[rows], lengths(hit)),
                          gene_id = as.character(unlist(hit, use.names = FALSE)))
      group <- intersect(c("group", "Cluster"), names(evidence))
      if (length(group)) genes$group <- rep(as.character(evidence[[group[1L]]]), lengths(hit))
      genes <- unique(genes)
    }
  }
  labels <- annotationText(table, "Description")[match(term, ids)]
  collection <- provenance$collection
  if (is.null(geneset)) {
    if (grouped) geneset <- x$inputs$geneset
    if (!grouped && is.list(x) && is.data.frame(x$geneset)) geneset <- x$geneset
  }
  context_genes <- genes
  if ("geneID_symbol" %in% names(evidence)) {
    symbols <- strsplit(as.character(evidence$geneID_symbol), "[/,]", perl = TRUE)
    gene_symbols <- data.frame(term_id = rep(ids[rows], lengths(symbols)),
                               gene_id = as.character(unlist(symbols, use.names = FALSE)))
    context_genes <- rbind(gene_symbols, genes[c("term_id", "gene_id")])
  }
  note <- if (gsea) {
    "NES \u7684\u7B26\u53F7\u8868\u793A\u57FA\u56E0\u96C6\u5BCC\u96C6\u5728\u8F93\u5165\u6392\u5E8F\u7684\u9AD8\u7AEF\u6216\u4F4E\u7AEF\u3002"
  } else {
    "ORA \u63CF\u8FF0\u5165\u9009\u57FA\u56E0\u76F8\u5BF9\u4E8E\u6240\u7528\u80CC\u666F\u7684\u8FC7\u5EA6\u4EE3\u8868\u6027\u3002"
  }
  if (grouped || any(c("group", "Cluster") %in% names(evidence))) {
    note <- c(note, "\u5404\u7EC4\u7ED3\u679C\u53EF\u4F5C\u63CF\u8FF0\u6027\u6BD4\u8F83\u3002\u7EC4\u7279\u5F02\u6027\u7ED3\u8BBA\u9700\u8981\u76F4\u63A5\u7684\u7EC4\u95F4\u68C0\u9A8C\u3002")
  }
  list(pathways = explainTerms(term, labels, geneset, context_genes, collection),
       evidence = evidence, genes = genes, note = note)
}
