#' Convert gene identifiers
#' @param id The gene or protein identifiers to convert.
#' @param transTo Target ID type. Defaults to \code{"entrez"}. Other targets
#'   include \code{"symbol"}, \code{"ensembl"}, and \code{"uniprot"}.
#' @param org Species. Defaults to human. Use \code{"mouse"} for mouse or
#'   consult \code{ensOrg_name} for more species.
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
#'   reference with a verified local cache. Optionally use exact OrgDb associations with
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
#' @importFrom dplyr filter pull select distinct arrange all_of if_any
#' @importFrom rlang .data
#'
#' @return data frame, first column is input id and others are converted id.
#'   With \code{fallback = "orgdb"} or a supplied reference, the \code{mapping_audit}
#'   attribute contains per-input status, candidates, and annotation provenance.
#'   A message reports the annotation version and its date when available.
#' @details OrgDb checks inputs without a Genekitr Entrez result. It prefers
#'   current symbols over aliases and uses the Ensembl namespace for Ensembl
#'   gene IDs. With \code{unique = TRUE}, a supplemental tie remains unresolved.
#'   Use \code{keepNA = TRUE} to retain unresolved inputs in the main table.
#' With a mouse reference, unresolved preferred conflicts and missing Entrez
#' targets have dedicated statuses. The audit identifies preferred and selected
#' candidates by original row, including lower-ranked evidence. Set
#' \code{unique = FALSE} to return all known preferred candidates.
#' With \code{options(genekitr.annotation_manifest_url = ...)}, supported
#' species use the same published annotation as \code{genInfo()} for all four
#' output types. A supplied local reference takes precedence.
#' @export
#'
#' @examples
#' \donttest{
#' # example1:
#' transId(
#'   id = c("Cyp2c23", "Fhit", "Gal3st2b", "Trp53", "Tp53"),
#'   transTo = "ensembl", org = "mouse", keepNA = FALSE
#' )
#'
#' ## example2: input id with one-to-many mapping and fake one
#' transId(
#'   id = c("MMD2", "HBD", "RNR1", "TEC", "BCC7", "FAKEID", "TP53"),
#'   transTo = c("entrez", "ensembl"), keepNA = TRUE
#' )
#'
#' # example3: auto-recognize ensembl version number
#' transId("ENSG00000141510.11", "symbol")
#'
#' # example4: search genes with case-insensitive
#' transId(c('nc886','ezh2','TP53'),transTo = "ensembl",org = 'hs',unique = TRUE)
#' }
#'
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
                    alias_policy = c("prioritize", "nomenclature")) {

  #--- args ---#
  org <- mapEnsOrg(organism = tolower(org))
  hgVersion <- match.arg(hgVersion)
  fallback <- match.arg(fallback)
  symbol_conflicts <- match.arg(symbol_conflicts)
  alias_policy <- match.arg(alias_policy)
  # if id has ensembl version, remove them
  # if(all(all %>% stringr::str_detect(.,'ENS'))) id <- stringr::str_split(id, "\\.", simplify = T)[, 1]

  transTo <- sapply(tolower(transTo), function(x) {
    if (grepl(x, "entrezid")) x <- "entrezid"
    if (grepl(x, "ensemblid")) x <- "ensembl"
    if (grepl(x, "symbolid")) x <- "symbol"
    if (grepl(x, "uniprot")) x <- "uniprot"
    return(x)
  }) %>% as.character()

  if (!all(tolower(transTo) %in% c("symbol", "entrezid", "ensembl", "uniprot"))) {
    stop("\nChoose 'transTo' argument from: \nsymbol | entrezid | ensembl | uniprot")
  }
  transTo <- base::unique(transTo)

  if (missing(entrez_reference) && is.null(mouse_reference)) {
    manifest_url <- sharedAnnotationURL(org, hgVersion)
    if (!is.null(manifest_url) && is.null(getOption("genekitr.entrez_reference"))) {
      if (fallback == "orgdb" && !org %in% c("hsapiens", "mmusculus")) {
        stop("'fallback = orgdb' supports human and mouse references.", call. = FALSE)
      }
      return(sharedTransId(id, transTo, org, unique, keepNA, manifest_url,
                           fallback == "orgdb", ensembl_id, symbol_conflicts, alias_policy))
    }
    if (is.null(manifest_url) && fallback == "none" && is.null(ensembl_id) &&
        symbol_conflicts == "prioritize" && alias_policy == "prioritize") {
      snapshot <- speciesAnnotation(org, hgVersion)
      if (!is.null(snapshot)) {
        return(querySpeciesAnnotation(snapshot, id, unique, keepNA, transTo))
      }
    }
  }

  if (missing(entrez_reference) && is.null(mouse_reference) &&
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
    return(evidenceEntrez(id, entrez_reference, org, unique, keepNA, use_orgdb,
                          ensembl_id, symbol_conflicts, alias_policy, transTo))
  }
  if (!is.null(mouse_reference)) {
    if (org != "mmusculus" || !identical(transTo, "entrezid") || hgVersion != "v38") {
      stop("'mouse_reference' requires mouse to Entrez with the default hgVersion.",
           call. = FALSE)
    }
    return(mouseEntrez(id, mouse_reference, ensAnno(org, hgVersion = hgVersion, version_note = TRUE),
                       unique, keepNA, use_orgdb))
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
  lookup_primary <- function(keys) {
    tryCatch({
      all <- ensAnno(org, hgVersion = hgVersion, version_note = show_annotation)
      show_annotation <<- FALSE
      keytype <- gentype(id = keys, data = all, org = org) %>% tolower()

      if(keytype != 'symbol'){
        legacyGenInfo(keys, org, unique, keepNA, hgVersion) %>%
          dplyr::mutate( !! keytype := input_id) %>%
          dplyr::select(input_id, all_of(transTo)) %>%
          distinct()
      }else{
        legacyGenInfo(keys, org, unique, keepNA, hgVersion) %>%
          dplyr::select(input_id, all_of(transTo)) %>%
          distinct()
      }
    }, error = function(e) {
      if (use_orgdb && identical(conditionMessage(e), "Wrong organism or input id has no match!")) {
        return(data.frame(input_id = character(), entrezid = character()))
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
    id <- original_id
  } else {
    if (all(id %>% stringr::str_detect(., "ENS"), na.rm = TRUE)) {
      id <- stringr::str_split(id, "\\.", simplify = TRUE)[, 1]
    }
    id <- replace_greek(id)
    res <- lookup_primary(id)
    if (!keepNA) {
      res <- res %>%
        dplyr::filter(dplyr::if_any(-input_id, ~ !is.na(.x)))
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

  if (use_orgdb && !length(id)) return(res)
  percent <- paste(round(100 * n_new / length(unique(id)), 2), "%", sep = "")
  sapply(seq_along(transTo), function(x) {
    # x = 1
    message(percent[x], " genes are mapped to ", transTo[x])
  }) %>% invisible()


  return(res)
}
