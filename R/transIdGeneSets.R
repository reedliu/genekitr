transIdTerms <- function(id, collection) {
  token <- trimws(as.character(id))
  if (!is.null(collection)) {
    return(data.frame(row = seq_along(token), token = token,
                      source = rep("collection", length(token)), kegg_code = rep(NA_character_, length(token))))
  }
  go <- grepl("^GO:[0-9]{7}$", token, ignore.case = TRUE)
  explicit <- grepl("^path:", token, ignore.case = TRUE)
  bare <- sub("^path:", "", token, ignore.case = TRUE)
  kegg <- ifelse(explicit, tolower(bare), bare)
  # Bare KEGG prefixes use lowercase. Uppercase gene symbols such as
  # MGC70870 and LOC93463 can otherwise collide with valid KEGG prefixes.
  pathway <- grepl("^[a-z][a-z0-9]+[0-9]{5}$", kegg)
  if (!any(go | pathway)) return(NULL)
  code <- sub("[0-9]{5}$", "", kegg)
  if (any(pathway)) pathway <- pathway & code %in% c("map", geneset::kegg_org$kegg_name)
  if (!any(go | pathway)) return(NULL)

  token[go] <- toupper(token[go])
  token[pathway] <- kegg[pathway]
  source <- rep("gene", length(token))
  source[go] <- "GO"
  source[pathway] <- "KEGG"
  data.frame(row = seq_along(token), token = token, source = source,
             kegg_code = ifelse(pathway & code != "map", code, NA_character_))
}

transIdTermOrganism <- function(terms, org, default_org, collection) {
  codes <- unique(terms$kegg_code[!is.na(terms$kegg_code)])
  if (length(codes) > 1L) stop("Query pathways from one species per call.", call. = FALSE)
  pathway_org <- NULL
  if (length(codes)) {
    species <- ensOrg_name_data()
    kegg <- geneset::kegg_org
    latin <- kegg$latin_full_name[match(codes, kegg$kegg_name)]
    pathway_org <- species$latin_short_name[match(tolower(latin), tolower(species$latin_full_name))]
    if (is.na(pathway_org)) stop("This KEGG species is unavailable in Genekitr.", call. = FALSE)
  }

  declared <- if (is.list(collection) && !is.data.frame(collection)) collection$organism
  if (length(declared) == 1L && !is.na(declared) && nzchar(declared)) {
    declared <- mapEnsOrg(tolower(declared))
  } else {
    declared <- NULL
  }
  if (default_org && length(pathway_org)) org <- pathway_org
  if (default_org && length(declared)) org <- declared
  if (length(pathway_org) && tolower(org) %in% codes) org <- pathway_org
  org <- mapEnsOrg(tolower(org))
  if (length(pathway_org) && !identical(org, pathway_org)) {
    stop("The KEGG pathway prefix does not match 'org'.", call. = FALSE)
  }
  if (length(declared) && !identical(org, declared)) {
    stop("The supplied gene-set collection does not match 'org'.", call. = FALSE)
  }
  org
}

transGeneSets <- function(id, terms, org, collection, convert, targets, keep_na, addinfo) {
  values <- c(targets, if (addinfo) "summary")
  members <- data.frame(row = integer(), term_name = character(), gene_id = character(),
                        member = character())
  results <- list()
  annotations <- list()
  conversion <- list()

  # Load only the collections requested and keep their provenance.
  if (is.null(collection)) {
    species <- ensOrg_name_data()
    latin <- species$latin_full_name[match(org, species$latin_short_name)]
    if (any(terms$source == "GO")) {
      keys <- terms[terms$source == "GO", ]
      for (ont in c("bp", "cc", "mf")) {
        go <- geneset::getGO(org = latin, ont = ont)
        name <- paste0("GO_", ont)
        results[[name]] <- termMembers(keys, go)
        annotations[[name]] <- attr(go, "annotation")
        keys <- keys[!keys$row %in% results[[name]]$row, ]
        if (!nrow(keys)) break
      }
    }
    if (any(terms$source == "KEGG")) {
      kegg <- geneset::kegg_org
      code <- kegg$kegg_name[match(tolower(latin), tolower(kegg$latin_full_name))]
      if (is.na(code)) stop("This species is unavailable in KEGG.", call. = FALSE)
      keys <- terms[terms$source == "KEGG", ]
      keys$token <- sub("^map", code, keys$token)
      pathways <- geneset::getKEGG(org = code, category = "pathway")
      results$KEGG <- termMembers(keys, pathways)
      annotations$KEGG <- attr(pathways, "annotation")
    }
  } else {
    results$collection <- termMembers(terms, collection)
    annotations$collection <- attr(collection, "annotation")
  }

  members <- unique(do.call(rbind, c(list(members), results)))
  if (keep_na) {
    missing <- setdiff(terms$row[terms$source != "gene"], members$row)
    blank <- members[rep(NA_integer_, length(missing)), ]
    blank$row <- missing
    members <- rbind(members, blank)
  }
  # A member can occur in several terms. Resolve it once per ID type.
  versioned <- grepl("^ENS[A-Z]*G[0-9]+\\.[0-9]+$", members$member)
  members$member[versioned] <- sub("\\.[0-9]+$", "", members$member[versioned])
  valid <- !is.na(members$member)
  member_ids <- members$member[valid]
  types <- ifelse(grepl("^[0-9]+$", member_ids), "entrezid",
                  ifelse(grepl("^ENS[A-Z]*G[0-9]+(\\.[0-9]+)?$", member_ids), "ensembl", "auto"))
  for (type in unique(types)) {
    keys <- unique(member_ids[types == type])
    conversion[[type]] <- convert(keys, TRUE, if (type != "auto") type, allow_unmatched = TRUE)
  }
  genes <- terms[terms$source == "gene", ]
  if (nrow(genes)) {
    conversion$direct <- convert(unique(as.character(id)[genes$row]), keep_na, allow_unmatched = TRUE)
  }
  if (addinfo && any(vapply(conversion, function(x) "summary_source" %in% names(x), logical(1)))) {
    values <- c(values, "summary_source")
    conversion <- lapply(conversion, function(x) {
      if (!"summary_source" %in% names(x)) x$summary_source <- rep(NA_character_, nrow(x))
      x
    })
  }
  members_only <- conversion[setdiff(names(conversion), "direct")]
  converted <- do.call(rbind, lapply(members_only, function(x) x[c("input_id", values)]))
  if (is.null(converted)) {
    converted <- as.data.frame(stats::setNames(rep(list(character()), length(values) + 1L), c("input_id", values)))
  }
  members$member_order <- seq_len(nrow(members))
  expanded <- merge(members, converted, by.x = "member", by.y = "input_id", all.x = TRUE, sort = FALSE)
  expanded <- expanded[order(expanded$member_order), c("row", "term_name", "gene_id", values)]

  if (nrow(genes)) {
    genes <- merge(data.frame(row = genes$row, input_id = as.character(id)[genes$row]),
                   conversion$direct[c("input_id", values)], by = "input_id", sort = FALSE)
    genes$term_name <- genes$gene_id <- rep(NA_character_, nrow(genes))
    expanded <- rbind(expanded, genes[names(expanded)])
  }
  expanded <- expanded[order(expanded$row), , drop = FALSE]
  result <- data.frame(input_id = as.character(id)[expanded$row], expanded[setdiff(names(expanded), "row")],
                       row.names = NULL)
  attr(result, "geneset_annotation") <- annotations
  attr(result, "mapping_audit") <- Filter(Negate(is.null), lapply(conversion, attr, which = "mapping_audit"))
  version <- unique(Filter(Negate(is.null), lapply(conversion, attr, which = "annotation_version")))
  if (length(version) == 1L) attr(result, "annotation_version") <- version[[1L]]
  if (addinfo) {
    attr(result, "summary_source") <- unique(unlist(lapply(conversion, attr, which = "summary_source")))
  }
  result
}

termMembers <- function(keys, collection) {
  pairs <- if (is.data.frame(collection)) collection else collection$geneset
  if (!is.data.frame(pairs) || ncol(pairs) < 2L) {
    stop("'geneset' must be a term/gene data frame or a collection with $geneset.", call. = FALSE)
  }
  terms <- as.character(pairs[[1L]])
  ids <- as.character(pairs[[2L]])
  keep <- terms %in% keys$token[!is.na(keys$token)] & !is.na(ids) & nzchar(trimws(ids))
  pairs <- unique(data.frame(token = terms[keep], gene_id = ids[keep], member = trimws(ids[keep])))
  labels <- if (!is.data.frame(collection)) collection$geneset_name
  pairs$term_name <- if (is.data.frame(labels) && ncol(labels) >= 2L) {
    as.character(labels[[2L]])[match(pairs$token, labels[[1L]])]
  } else {
    rep(NA_character_, nrow(pairs))
  }
  merge(keys[c("row", "token")], pairs, by = "token", sort = FALSE)[c("row", "term_name", "gene_id", "member")]
}
