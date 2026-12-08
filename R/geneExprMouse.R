exprMouseTumorModels <- function(columns) {
  samples <- setdiff(columns, c("GeneID", "gene_short_name"))
  if (!all(c("GeneID", "gene_short_name") %in% columns) ||
      !length(samples) || any(!grepl("^.+-(Base|NT|LEN)-[0-9]+$", samples)) ||
      anyDuplicated(columns)) {
    stop("The mouse tumor TPM fields have changed.", call. = FALSE)
  }
  stats::setNames(sub("-(Base|NT|LEN)-[0-9]+$", "", samples), samples)
}

exprMouseTumor <- function(ids, study = NULL) {
  table <- utils::read.delim(exprArchive("mouse_tumor"), check.names = FALSE, quote = "")
  model <- exprMouseTumorModels(names(table))
  samples <- names(model)
  model <- unname(model)
  if (!is.null(study)) {
    selected <- biosampleMatch(study, sort(unique(model)), "mouse tumor model",
                               "listStudies(source = 'mouse_tumor')")
    keep <- model %in% selected
    samples <- samples[keep]
    model <- model[keep]
  }
  condition <- sub("^.*-(Base|NT|LEN)-[0-9]+$", "\\1", samples)
  conditions <- c(Base = "Untreated baseline", NT = "Day 8 untreated", LEN = "Day 8 lenvatinib")
  hits <- exprMatches(ids, table$GeneID, table$gene_short_name)
  dplyr::bind_rows(lapply(which(lengths(hits) == 1L), function(i) {
    row <- hits[[i]]
    exprSummary(as.numeric(table[row, samples]), model, rep(NA_character_, length(samples)),
                i, ids[i], table$gene_short_name[row],
                sample_types = unname(conditions[condition]))
  }))
}

exprMouseImmune <- function(ids) {
  table <- utils::read.csv(exprArchive("mouse_immune"), check.names = FALSE)
  samples <- setdiff(names(table), "GeneSymbol")
  if (!"GeneSymbol" %in% names(table) || !length(samples) ||
      any(!grepl("#[0-9]+$", samples)) || anyDuplicated(names(table))) {
    stop("The ImmGen count fields have changed.", call. = FALSE)
  }
  groups <- sub("#[0-9]+$", "", samples)
  totals <- colSums(table[samples])
  if (any(!is.finite(totals) | totals <= 0)) {
    stop("The ImmGen count table contains invalid sample totals.", call. = FALSE)
  }
  symbols <- toupper(table$GeneSymbol)
  symbols[duplicated(symbols) | duplicated(symbols, fromLast = TRUE)] <- NA_character_
  hits <- match(exprGeneKey(ids), symbols)
  hits[is.na(ids) | !nzchar(ids)] <- NA_integer_
  dplyr::bind_rows(lapply(which(!is.na(hits)), function(i) {
    row <- hits[i]
    exprSummary(as.numeric(table[row, samples]) * 1e6 / totals, groups,
                rep(NA_character_, length(samples)), i, ids[i], table$GeneSymbol[row])
  }))
}

exprAllenQuery <- function(criteria) {
  url <- "https://api.brain-map.org/api/v2/data/query.json"
  response <- tryCatch(contextJson(url, c(criteria = criteria), timeout = 12),
                       error = function(e) contextJson(url, c(criteria = criteria), timeout = 12))
  if (!isTRUE(response$success) || response$num_rows != response$total_rows) {
    stop("Allen Atlas did not return a complete query result.", call. = FALSE)
  }
  response$msg
}

exprMouseDev <- function(ids) {
  keys <- exprGeneKey(ids)
  query <- unique(keys[which(grepl("^[A-Z0-9_.-]{1,60}$", keys) &
                              !grepl("^ENSMUSG[0-9]+$", keys))])
  experiments <- lapply(query, function(key) {
    gene_filter <- if (grepl("^[0-9]+$", key)) {
      paste0("entrez_id$eq", key)
    } else {
      paste0("acronym$il'", key, "'")
    }
    criteria <- paste0("model::SectionDataSet,rma::criteria,[failed$eqfalse],products[id$eq3],",
                       "genes[", gene_filter, "],plane_of_section[name$eq'sagittal'],",
                       "rma::include,genes,reference_space(age),rma::options[num_rows$eqall]")
    records <- exprAllenQuery(criteria)
    if (!nrow(as.data.frame(records))) return(NULL)
    gene <- vapply(records$genes, function(info) {
      hit <- which(toupper(info$acronym) == key | as.character(info$entrez_id) == key)
      if (length(hit) == 1L) info$acronym[hit] else NA_character_
    }, character(1))
    age <- records$reference_space$age
    if (!all(c("name", "days", "embryonic") %in% names(age))) {
      stop("The Allen Atlas developmental age fields have changed.", call. = FALSE)
    }
    data.frame(id = records$id, gene = gene, stage = age$name,
               age_days = age$days, embryonic = age$embryonic)
  })
  names(experiments) <- query
  overview <- dplyr::bind_rows(experiments)
  if (!nrow(overview)) return(NULL)
  datasets <- unique(overview$id[!is.na(overview$gene) & !is.na(overview$stage)])
  batches <- split(datasets, (seq_along(datasets) - 1L) %/% 4L)
  regions <- dplyr::bind_rows(lapply(batches, function(batch) {
    criteria <- paste0("model::StructureUnionize,rma::criteria,[section_data_set_id$in",
                       paste(batch, collapse = ","), "],rma::include,structure,rma::options",
                       "[only$eq'section_data_set_id,structure_id,expression_energy,name,acronym']",
                       "[num_rows$eqall]")
    records <- exprAllenQuery(criteria)
    if (!nrow(as.data.frame(records))) return(NULL)
    data.frame(id = records$section_data_set_id, region_id = records$structure_id,
               region = records$structure$name, region_acronym = records$structure$acronym,
               energy = records$expression_energy)
  }))
  if (!nrow(regions)) return(NULL)
  dplyr::bind_rows(lapply(which(keys %in% names(experiments)), function(i) {
    info <- experiments[[keys[i]]]
    info <- info[!is.na(info$gene) & !is.na(info$stage), , drop = FALSE]
    observations <- merge(regions, info, by = "id")
    if (!nrow(observations)) return(NULL)
    keys <- paste(observations$stage, observations$region_id, sep = "\r")
    rows <- exprSummary(observations$energy, keys, rep(NA_character_, nrow(observations)),
                        i, ids[i], observations$gene[1L],
                        stages = observations$stage)
    matched <- match(rows$group, keys)
    rows$group <- observations$region[matched]
    rows$region_id <- observations$region_id[matched]
    rows$region_acronym <- observations$region_acronym[matched]
    rows$age_days <- observations$age_days[matched]
    rows[order(!observations$embryonic[matched], rows$age_days, rows$group, rows$region_id),
         , drop = FALSE]
  }))
}
