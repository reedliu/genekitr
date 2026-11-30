#' Transform id among symbol, entrezid,  ensembl and uniprot.
#' @param id Gene ids or protein ids.
#' @param transTo Transform to what type. User could select one or more from
#' "symbol", "entrez", "ensembl" or "uniprot."
#' @param org Latin organism shortname from `ensOrg_name`. Default is human.
#' @param unique Logical. When TRUE, prefer a matching human symbol with HGNC support and a unique Entrez target, then use the existing record selection rules. Default is FALSE.
#' @param keepNA If some id has no match at all, keep it or not. Default is FALSE.
#' @param hgVersion Select human genome build version from "v38" (default) and "v19".
#' @param fallback Set to \code{"orgdb"} to supplement human or mouse
#'   conversions to Entrez using \pkg{org.Hs.eg.db} or \pkg{org.Mm.eg.db}.
#'   Use the default \code{hgVersion = "v38"} setting.
#'   Supports symbols, aliases, and Ensembl gene IDs. Default is \code{"none"}.
#' @importFrom dplyr filter pull select distinct arrange all_of if_any
#' @importFrom rlang .data
#'
#' @return data frame, first column is input id and others are converted id.
#'   With \code{fallback = "orgdb"}, the \code{mapping_audit} attribute contains
#'   per-input status, candidate evidence, and the supplemental source version.
#' @details OrgDb checks inputs without a Genekitr Entrez result. It prefers
#'   current symbols over aliases and uses the Ensembl namespace for Ensembl
#'   gene IDs. With \code{unique = TRUE}, a supplemental tie remains unresolved.
#'   Use \code{keepNA = TRUE} to retain unresolved inputs in the main table.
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
                    transTo,
                    org = "hs",
                    unique = FALSE,
                    keepNA = FALSE,
                    hgVersion = c("v38","v19"),
                    fallback = c("none", "orgdb")) {

  #--- args ---#
  org <- mapEnsOrg(organism = tolower(org))
  hgVersion <- match.arg(hgVersion)
  fallback <- match.arg(fallback)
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

  use_orgdb <- fallback == "orgdb"
  if (use_orgdb) {
    if (!identical(transTo, "entrezid") || !org %in% c("hsapiens", "mmusculus") || hgVersion != "v38") {
      stop("OrgDb fallback currently supports human and mouse conversion to Entrez only, with the default hgVersion.",
           call. = FALSE)
    }
    original_id <- as.character(id)
    id <- trimws(original_id)
  }

  lookup_primary <- function(keys) {
    tryCatch({
      all <- ensAnno(org,hgVersion = hgVersion)
      keytype <- gentype(id = keys, data = all, org = org) %>% tolower()

      if(keytype != 'symbol'){
        genInfo(keys, org, unique, keepNA,hgVersion) %>%
          dplyr::mutate( !! keytype := input_id) %>%
          dplyr::select(input_id, all_of(transTo)) %>%
          distinct()
      }else{
        genInfo(keys, org, unique, keepNA,hgVersion) %>%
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
