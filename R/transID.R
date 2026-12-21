#' Convert gene IDs or expand pathway members
#'
#' Convert mixed symbols, aliases, Entrez, Ensembl and UniProt IDs to a common format
#' for joins or enrichment. Supply a GO or KEGG term to retrieve its member genes.
#' @param id Gene, protein, GO, or KEGG pathway identifiers. Supply
#'   \code{geneset} to look up terms from another collection.
#'   Use the lowercase KEGG identifier (\code{"hsa04110"}) or an explicit
#'   prefix (\code{"path:HSA04110"}) to indicate a KEGG pathway.
#' @param transTo Target ID type. Defaults to \code{"entrez"}. Other targets
#'   include \code{"symbol"}, \code{"ensembl"}, and \code{"uniprot"}.
#' @param org Species. Defaults to human. Use \code{"mouse"} for mouse or
#'   consult \code{ensOrg_name} for more species. A species-specific KEGG
#'   pathway ID sets the species when \code{org} is omitted.
#' @param unique Set to \code{TRUE} to request a single target per input.
#'   With an Entrez reference, ties between preferred targets are unresolved.
#' @param keepNA Set to \code{TRUE} to retain inputs without a result as NA.
#' @param hgVersion Select human genome build version from "v38" (default) and "v19".
#' @param fallback Set to \code{"orgdb"} to supplement human or mouse
#'   conversions to Entrez using \pkg{org.Hs.eg.db} or \pkg{org.Mm.eg.db}.
#'   Use the default \code{hgVersion = "v38"} setting.
#'   Supports symbols, aliases, and Ensembl gene IDs. Default is \code{"none"}.
#' @param mouse_reference Path to a frozen Genekitr mouse reference TSV or
#'   TSV.GZ. Supports mouse to Entrez.
#'   Preserves spelling and reports conflicts among preferred candidates.
#' @param entrez_reference Frozen Genekitr Entrez reference TSV or TSV.GZ. Applies
#'   to \code{transTo = "entrez"} and the default genome-build setting.
#'   Set the R option \code{genekitr.entrez_reference} to reuse a local
#'   reference across calls. An explicit \code{entrez_reference} overrides
#'   the option. Set \code{genekitr.entrez_manifest_url} to use a published
#'   reference with a verified local cache. If a legacy UniProt or Entrez index cannot be read, genekitr can look up IDs in the loaded annotation. The annotation version stays the same. Optionally use exact OrgDb associations with
#'   \code{fallback = "orgdb"}.
#' @param ensembl_id Optional character vector of original Ensembl gene IDs
#'   aligned by row to \code{id}. Requires \code{entrez_reference}.
#'   Each supplied ID determines the corresponding row's mapping.
#'   Use NA or an empty string for rows that should use the original input.
#'   The audit reports disagreements with the input and unavailable mappings.
#' @param symbol_conflicts With a frozen Entrez reference, prefer HGNC or MGI
#'   current symbols when they disagree with NCBI Gene (\code{"prioritize"}),
#'   or retain both at the preferred tier (\code{"abstain"}). In unique
#'   mode, a conflicting preferred tier leaves the query unresolved.
#'   \code{"crosscheck"} uses the default ranking and checks exact HGNC or MGI
#'   names without an original Ensembl ID. A conflicting unique NCBI target
#'   for the same linked Ensembl gene blocks a unique assignment. The audit
#'   records both targets. Candidate mode retains the ranked candidates.
#' @param alias_policy With a frozen Entrez reference, use \code{"prioritize"}
#'   for the existing evidence order, or \code{"nomenclature"} to give exact
#'   HGNC or MGI previous symbols and aliases equal priority when no exact
#'   current symbol from that authority exists. In unique mode, multiple
#'   preferred targets leave the query unresolved.
#' @param geneset Optional collection returned by the \pkg{geneset} package
#'   or a data frame with term and member identifiers in its first two columns.
#'   When supplied, all inputs are looked up in this collection.
#' @param addinfo Set to \code{TRUE} to append the available gene
#'   functional summary as \code{summary}. The versioned model-organism
#'   annotations also provide a \code{summary_source} column. Missing
#'   summaries are NA. For shared human and mouse references, missing summaries
#'   use Alliance descriptions as in \code{genInfo()}.
#' @param to Short name for \code{transTo}. Supply only one of these arguments.
#' @importFrom dplyr filter pull select distinct arrange all_of if_any
#' @importFrom rlang .data
#'
#' @return A data frame keyed by \code{input_id}, with columns for the requested IDs. An
#'   input can have multiple matches. \code{keepNA = TRUE} retains unresolved inputs and
#'   \code{addinfo = TRUE} adds available functional summaries. Pathway queries also
#'   return the original member ID (\code{gene_id}) and \code{term_name}.
#' @details Conversion evidence is available in the \code{mapping_audit}
#'   attribute when supported by the reference. Check its candidates
#'   before using an ambiguous mapping in downstream analysis.
#'
#'   OrgDb checks inputs without a Genekitr Entrez result. It prefers
#'   current symbols over aliases and uses the Ensembl namespace for Ensembl
#'   gene IDs. With \code{unique = TRUE}, a supplemental tie remains unresolved.
#'   Use \code{keepNA = TRUE} to retain unresolved inputs in the main table.
#' With a mouse reference, unresolved preferred conflicts and missing Entrez
#' targets have dedicated statuses. The audit identifies preferred and selected
#' candidates by original row, including lower-ranked evidence. Set
#' \code{unique = FALSE} to return all known preferred candidates.
#' Supported species use the same versioned annotation as \code{genInfo()}
#' for all four output types. The first lookup may download the reference.
#' A supplied local reference takes precedence. The result has
#' an \code{annotation_version} attribute.
#' GO and KEGG pathway membership comes from \pkg{geneset}. Generic KEGG
#' IDs such as \code{map04110} are resolved for the selected species.
#' With \code{addinfo = TRUE}, human and mouse references without a
#' summary field use published legacy Genekitr summaries joined by Entrez
#' ID. The \code{summary_source} attribute identifies that source.
#' With term input, the \code{geneset_annotation} attribute records available
#' collection provenance and \code{mapping_audit} contains audits for the
#' member conversion batches.
#'
#' For queries against the shared human and mouse annotation, a discontinued
#' numeric Gene ID can follow an explicit NCBI replacement chain if the final
#' ID is active in the same species and the change predates or matches the
#' annotation date. The bundled NCBI Gene history
#' snapshot was retrieved on 2026-12-16. See \code{attr(x, "mapping_audit")$history}
#' for the old ID, replacement chain and last change date.
#' An explicit Ensembl input preserves its matched identifier. For reverse
#' lookups, \code{unique = TRUE} prefers a single HGNC or MGI Ensembl link
#' when unambiguous in both directions. Inspect \code{ensembl_candidates}
#' in the audit for alternatives. With \code{unique = FALSE}, all links for
#' the selected genes are available. Multiple links can describe the same
#' gene. Do not sum expression across rows produced by such a join.
#' If several target combinations remain tied, unique mode leaves the
#' conversion unresolved. Use \code{keepNA = TRUE} to keep its original row.
#' @seealso \code{\link{genInfo}("DDI2", history = TRUE)} for NCBI Gene ID replacements.
#'   \cr
#'   \href{https://github.com/reedliu/genekitr/blob/v2.0.0/docs/v2/GENE_IDS.md}{V2 workflow guide}
#' @export
#'
#' @examples
#' \donttest{
#' transId("TP53")
#' transId(c("6248", "RSC1A1"), to = "symbol", keepNA = TRUE)
#' transId(c("DDI2", "6248"), "ensembl", unique = TRUE, keepNA = TRUE)
#' transId(c("TP53", "672", "ENSG00000146648"), c("symbol", "entrez"), keepNA = TRUE)
#' transId("hsa04110", "symbol")
#' }
transId <- function(id,
                    transTo = "entrez",
                    org = "hs",
                    unique = FALSE,
                    keepNA = FALSE,
                    hgVersion = c("v38","v19"),
                    fallback = c("none", "orgdb"),
                    mouse_reference = NULL,
                    entrez_reference = NULL,
                    ensembl_id = NULL,
                    symbol_conflicts = c("prioritize", "abstain", "crosscheck"),
                    alias_policy = c("prioritize", "nomenclature"),
                    geneset = NULL,
                    addinfo = FALSE,
                    to = NULL) {

  if (!is.null(to)) {
    if (!missing(transTo)) stop("Supply either 'to' or 'transTo', not both.", call. = FALSE)
    transTo <- to
  }

  #--- args ---#
  hgVersion <- match.arg(hgVersion)
  fallback <- match.arg(fallback)
  symbol_conflicts <- match.arg(symbol_conflicts)
  alias_policy <- match.arg(alias_policy)
  targets <- c(entrez = "entrezid", entrezid = "entrezid", symbol = "symbol",
               symbolid = "symbol", ensembl = "ensembl", ensemblid = "ensembl",
               uniprot = "uniprot")
  transTo <- unname(targets[tolower(trimws(as.character(transTo)))])
  if (!length(transTo) || anyNA(transTo)) {
    stop("Choose 'to' or 'transTo' from symbol, entrez, entrezid, ensembl or uniprot.", call. = FALSE)
  }
  transTo <- base::unique(transTo)
  if (!is.logical(addinfo) || length(addinfo) != 1L || is.na(addinfo)) {
    stop("'addinfo' must be TRUE or FALSE.", call. = FALSE)
  }
  terms <- transIdTerms(id, geneset)
  if (is.null(terms)) {
    org <- mapEnsOrg(tolower(org))
  } else {
    org <- transIdTermOrganism(terms, org, missing(org), geneset)
  }

  configured <- missing(entrez_reference)
  summaries <- local({
    info <- NULL
    function(ids) {
      if (!length(ids) || all(is.na(ids))) return(rep(NA_character_, length(ids)))
      if (is.null(info)) info <<- legacySummaryTable(org, hgVersion)
      refseqSummaryByEntrez(info, ids)
    }
  })
  convert <- function(keys, keep_na, input_type = NULL, allow_unmatched = FALSE) {
    convertGeneIds(keys, transTo, org, unique, keep_na, hgVersion, fallback,
                   mouse_reference, entrez_reference, ensembl_id, symbol_conflicts,
                   alias_policy, configured, addinfo, summaries, input_type, allow_unmatched)
  }
  if (!is.null(terms)) {
    if (!is.null(ensembl_id)) stop("'ensembl_id' requires gene-only input.", call. = FALSE)
    return(transGeneSets(id, terms, org, geneset, convert, transTo, keepNA, addinfo))
  }
  convert(id, keepNA)
}

convertGeneIds <- function(id, transTo, org, unique, keepNA, hgVersion, fallback,
                           mouse_reference, entrez_reference, ensembl_id, symbol_conflicts,
                           alias_policy, configured, addinfo, summaries, input_type,
                           allow_unmatched, mixed = FALSE) {

  if (configured && is.null(mouse_reference)) {
    manifest_url <- sharedAnnotationURL(org, hgVersion)
    use_custom_entrez <- is.null(getOption("genekitr.annotation_manifest_url")) &&
      !is.null(getOption("genekitr.entrez_manifest_url")) &&
      length(transTo) == 1L && transTo %in% c("entrezid", "uniprot")
    if (!is.null(manifest_url) && !use_custom_entrez && is.null(getOption("genekitr.entrez_reference"))) {
      if (fallback == "orgdb" && !org %in% c("hsapiens", "mmusculus")) {
        stop("'fallback = orgdb' supports human and mouse references.", call. = FALSE)
      }
      return(sharedTransId(id, transTo, org, unique, keepNA, manifest_url,
                           fallback == "orgdb", ensembl_id, symbol_conflicts, alias_policy,
                           addinfo, summaries))
    }
    if (is.null(manifest_url) && fallback == "none" && is.null(ensembl_id) &&
        symbol_conflicts == "prioritize" && alias_policy == "prioritize") {
      snapshot <- speciesAnnotation(org, hgVersion)
      if (!is.null(snapshot)) {
        return(querySpeciesAnnotation(snapshot, id, unique, keepNA, transTo, addinfo))
      }
    }
  }

  if (configured && is.null(mouse_reference) &&
      org %in% names(entrezEnsemblPrefixes) && length(transTo) == 1L &&
      transTo %in% c("entrezid", "uniprot") && hgVersion == "v38") {
    entrez_reference <- getOption("genekitr.entrez_reference")
    manifest_url <- getOption("genekitr.entrez_manifest_url")
    if (is.null(entrez_reference) && !is.null(manifest_url)) {
      if (identical(transTo, "uniprot") || any(isUniProtAccession(id))) {
        manifest_url <- sub("latest\\.json$", "uniprot/latest.json", manifest_url)
      } else if (org %in% c("rnorvegicus", "drerio") && is.character(manifest_url)) {
        manifest_url <- sub("latest\\.json$", "additional-species/latest.json", manifest_url)
      }
      entrez_reference <- publishedEntrezReference(manifest_url)
    }
  }

  use_orgdb <- fallback == "orgdb"
  if (!is.null(ensembl_id) && is.null(entrez_reference)) {
    stop("'ensembl_id' requires 'entrez_reference'.", call. = FALSE)
  }
  if (symbol_conflicts != "prioritize" && is.null(entrez_reference)) {
    stop("Non-default 'symbol_conflicts' requires 'entrez_reference'.", call. = FALSE)
  }
  if (alias_policy != "prioritize" && is.null(entrez_reference)) {
    stop("'alias_policy = nomenclature' requires 'entrez_reference'.", call. = FALSE)
  }
  if (!is.null(entrez_reference)) {
    if (!is.null(mouse_reference) || !org %in% names(entrezEnsemblPrefixes) ||
        length(transTo) != 1L || !transTo %in% c("entrezid", "uniprot") || hgVersion != "v38") {
      stop("'entrez_reference' requires a supported species, Entrez or UniProt output, and the default hgVersion.",
           call. = FALSE)
    }
    if (use_orgdb && !org %in% c("hsapiens", "mmusculus")) {
      stop("'fallback = orgdb' supports human and mouse references.", call. = FALSE)
    }
    result <- evidenceEntrez(id, entrez_reference, org, unique, keepNA, use_orgdb,
                             ensembl_id, symbol_conflicts, alias_policy, transTo,
                             summaries = if (addinfo) summaries)
    if (addinfo && org %in% c("hsapiens", "mmusculus")) {
      attr(result, "summary_source") <- "legacy Genekitr gene annotation"
    }
    return(result)
  }
  if (!is.null(mouse_reference)) {
    if (org != "mmusculus" || !identical(transTo, "entrezid") || hgVersion != "v38") {
      stop("'mouse_reference' requires mouse to Entrez with the default hgVersion.",
           call. = FALSE)
    }
    annotation <- ensAnno(org, hgVersion = hgVersion, version_note = TRUE)
    result <- mouseEntrez(id, mouse_reference, annotation, unique, keepNA, use_orgdb)
    if (addinfo) {
      result$summary <- refseqSummaryByEntrez(annotation, result$entrezid)
      attr(result, "summary_source") <- "legacy Genekitr gene annotation"
    }
    return(result)
  }
  if (use_orgdb) {
    if (!identical(transTo, "entrezid") || !org %in% c("hsapiens", "mmusculus") || hgVersion != "v38") {
      stop("OrgDb fallback currently supports human and mouse conversion to Entrez only, with the default hgVersion.",
           call. = FALSE)
    }
    original_id <- as.character(id)
    id <- trimws(original_id)
  }

  show_annotation <- TRUE
  lookup_primary <- function(keys, type = input_type) {
    tryCatch({
      all <- ensAnno(org, hgVersion = hgVersion, version_note = show_annotation)
      show_annotation <<- FALSE
      keytype <- type
      if (is.null(keytype)) keytype <- tolower(gentype(id = keys, data = all, org = org))
      info <- legacyGenInfo(keys, org, unique, keepNA, hgVersion, keytype = type)
      if (keytype != "symbol") info[[keytype]] <- info$input_id
      result <- info[c("input_id", transTo)]
      if (addinfo) {
        result$summary <- refseqSummary(info)
        return(collapseMappedSummary(result, c("input_id", transTo)))
      }
      distinct(result)
    }, error = function(e) {
      if (identical(conditionMessage(e), "Wrong organism or input id has no match!")) {
        if (use_orgdb) return(data.frame(input_id = character(), entrezid = character()))
        if (allow_unmatched) {
          result <- data.frame(input_id = if (keepNA) keys else character())
          for (column in c(transTo, if (addinfo) "summary")) {
            result[[column]] <- rep(NA_character_, nrow(result))
          }
          return(result)
        }
      }
      stop(conditionMessage(e),
           "\nPlease check the input id, 'org' and 'transTo' arguments...", call. = FALSE)
    })
  }

  if (use_orgdb) {
    is_ensembl <- isOrgDbEnsemblGene(id, org)
    id[is_ensembl] <- sub("\\.[0-9]+$", "", toupper(id[is_ensembl]))
    id <- replace_greek(id)
    valid <- !is.na(id) & nzchar(id)
    blocks <- split(id[valid], is_ensembl[valid])
    res <- if (length(blocks)) do.call(rbind, lapply(blocks, lookup_primary)) else
      data.frame(input_id = character(), entrezid = character())
    res <- supplementEntrez(original_id, id, res, unique_only = unique,
                            keep_na = keepNA, org = org)
    if (addinfo) res$summary <- summaries(res$entrezid)
    id <- original_id
  } else if (mixed) {
    # The legacy lookup handles one input namespace at a time.
    ensembl <- grepl("^ENS[A-Z]*G[0-9]+(?:\\.[0-9]+)?$", toupper(id), perl = TRUE)
    uniprot <- isUniProtAccession(id)
    type <- ifelse(ensembl, "ensembl", ifelse(grepl("^[0-9]+$", id), "entrezid",
                   ifelse(uniprot, "uniprot", "symbol")))
    keys <- replace_greek(id)
    keys[ensembl] <- sub("\\.[0-9]+$", "", toupper(keys[ensembl]))
    keys[uniprot] <- toupper(keys[uniprot])
    res <- dplyr::bind_rows(lapply(split(seq_along(id), type), function(rows) {
      lookup <- lookup_primary(base::unique(keys[rows]), type[rows[1L]])
      inputs <- data.frame(key = keys[rows], original = id[rows])
      matches <- merge(inputs, lookup, by.x = "key", by.y = "input_id", sort = FALSE)
      names(matches)[names(matches) == "original"] <- "input_id"
      matches[c("input_id", transTo)]
    }))
    if (!keepNA) res <- res[stats::complete.cases(res[transTo]), , drop = FALSE]
  } else {
    if (all(id %>% stringr::str_detect(., "ENS"), na.rm = TRUE)) {
      id <- stringr::str_split(id, "\\.", simplify = TRUE)[, 1]
    }
    id <- replace_greek(id)
    res <- lookup_primary(id)
    if (!keepNA) {
      res <- res %>%
        dplyr::filter(dplyr::if_any(all_of(transTo), ~ !is.na(.x)))
    }

    # replace back greek letter
    res$input_id = replace_back(res$input_id)

    # convert factor to character
    res[] <- lapply(res, as.character)
  }

  ## calculate percent
  n_new <- sapply(transTo, function(x) {
    # x = transTo[1]
    res %>%
      dplyr::select(input_id, all_of(x)) %>%
      stats::na.omit() %>%
      distinct(input_id) %>%
      nrow()
  })

  if (addinfo) attr(res, "summary_source") <- "legacy Genekitr gene annotation"
  if (use_orgdb && !length(id)) return(res)
  percent <- paste(round(100 * n_new / length(unique(id)), 2), "%", sep = "")
  sapply(seq_along(transTo), function(x) {
    # x = 1
    message(percent[x], " genes are mapped to ", transTo[x])
  }) %>% invisible()


  return(res)
}
