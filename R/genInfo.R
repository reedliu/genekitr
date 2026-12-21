#' Look up genes or variants
#'
#' Use gene IDs to find names, biotypes and coordinates. Use rsIDs to find variant
#' alleles and consequences.
#' @param id Gene symbol, Ensembl gene ID, Entrez Gene ID, UniProt accession,
#'   or dbSNP rsID (for example, \code{"rs429358"}, with a lowercase \code{rs} prefix).
#'   Use NULL to return gene records for the entire organism.
#' @param org Latin organism shortname from \code{ensOrg_name}. Default is human.
#' @param unique Set to \code{TRUE} to prefer a single gene assignment.
#'   Ambiguity rules depend on the reference. Applies to gene queries.
#' @param keepNA Retain unmatched inputs with missing values. Defaults to \code{TRUE}.
#' @param hgVersion Select human genome build version from "v38" (default) and "v19".
#' @param fields Use \code{"default"} for the same core columns across organisms,
#'   or \code{"all"} for all fields supplied by the selected reference.
#' @param history Set to \code{TRUE} to add a \code{history} column with NCBI Gene ID
#'   replacement chains and their last change dates for the shared human and mouse
#'   annotation. Search by a current or retired ID, symbol or another supported gene
#'   identifier. All eligible chains for the resolved gene share one cell. Missing
#'   targets have \code{NA}. "No replacement recorded" means the snapshot has no
#'   eligible chain. Symbol-only renames and withdrawals without a replacement
#'   are outside this table. See the \code{history_source} attribute for provenance.
#' @importFrom dplyr filter mutate arrange relocate select all_of if_any everything
#' @importFrom rlang .data
#'
#' @return A data frame. Gene rows contain the input and matched identifiers, biotype
#'   and genomic coordinates. Variant rows contain the resolved rsID, assembly,
#'   position, alleles and consequences. Multiple rows can share an input. \code{fields
#'   = "all"} adds available reference fields, such as a gene summary or transcript
#'   information.
#' @details With \code{history = TRUE}, use the default build and a gene identifier.
#'   Multiple replacement chains share one cell. The date in parentheses is
#'   the last change along each chain. Use \code{unique = TRUE} when you
#'   want one assignment for a gene with multiple Ensembl links.
#'   See \code{\link{transId}()} to convert identifiers without coordinates.
#'
#'   Query gene IDs and lowercase rsIDs separately.
#'   Use \code{hgVersion} to select the human assembly. Gene information
#'   depends on the reference for the selected species and build. When
#'   available, the \code{annotation_version} attribute identifies the reference.
#'   The first lookup may download the versioned annotation.
#'   For human and mouse, use \code{fields = "all"} to inspect \code{summary}.
#'   Missing summaries are supplemented by taxon and Gene ID from Alliance of
#'   Genome Resources descriptions in \href{https://www.ncbi.nlm.nih.gov/gene/}{NCBI Gene}
#'   (retrieved 2026-12-15). Inline attribution and dates are retained.
#'   Predicted activities require independent confirmation.
#'   Use \code{\link{genVariant}()} for human SNV allele and ClinVar links,
#'   or pass a resolved protein accession to \code{\link{genStructure}()}.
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
#' For individual queries with \code{unique = TRUE}, conflicting details of
#' a single resolved gene are left missing and saved under \code{alternative_records}
#' in the audit. This setting does not collapse a whole annotation table
#' requested with \code{id = NULL}.
#' @seealso \href{https://github.com/reedliu/genekitr/blob/v2.0.0/docs/v2/GENE_IDS.md}{V2 workflow guide}
#' @export
#'
#' @examples
#' \donttest{
#' x <- genInfo("DDI2", history = TRUE, unique = TRUE)
#' x[c("symbol", "entrezid", "history")]
#' attr(x, "history_source")
#' genInfo("76804", org = "mouse", history = TRUE)$history
#' genInfo(c("6248", "RSC1A1"), unique = TRUE)
#' genInfo(c("TP53", "ENSG00000012048", "1956"))
#' genInfo("Uap1l1", org = "mm", fields = "all")$summary
#' genInfo("rs429358")
#' }
genInfo <- function(id = NULL,
                    org = "hs",
                    unique = FALSE,
                    keepNA = TRUE,
                    hgVersion = c("v38", "v19"),
                    fields = c("default", "all"),
                    history = FALSE) {
  if (!is.logical(history) || length(history) != 1L || is.na(history)) {
    stop("'history' must be TRUE or FALSE.", call. = FALSE)
  }
  hgVersion <- match.arg(hgVersion)
  if (history) {
    if (is.character(id) && any(isSnpId(trimws(id)), na.rm = TRUE)) {
      stop("Gene ID history requires gene identifiers. For rsIDs omit 'history'.", call. = FALSE)
    }
    species <- mapEnsOrg(tolower(org))
    if (!species %in% c("hsapiens", "mmusculus") ||
        is.null(sharedAnnotationURL(species, hgVersion))) {
      stop("Gene ID history requires the shared human or mouse annotation and hgVersion = 'v38'.",
           call. = FALSE)
    }
  }
  out <- queryGenInfo(id, org, unique, keepNA, hgVersion, match.arg(fields))
  if (history) out <- addGeneHistory(out, species)
  out
}

# Join on resolved Gene IDs, never on a name that may have been reassigned.
# Multiple past IDs must not multiply the rows of an expression join.
addGeneHistory <- function(out, org) {
  date <- attr(out, "annotation_version")$date
  if (length(date) != 1L || is.na(date)) {
    stop("The annotation date is required for Gene ID history.", call. = FALSE)
  }
  h <- geneHistory(org)
  h <- h[h$date <= gsub("-", "", date, fixed = TRUE) & h$current %in% out$entrezid, ]
  label <- rep(NA_character_, nrow(out))
  label[!is.na(out$entrezid)] <- "No replacement recorded"
  if (nrow(h)) {
    changed <- as.Date(h$date, "%Y%m%d")
    h <- h[order(changed, h$old), ]
    text <- paste0(gsub(">", " -> ", h$chain, fixed = TRUE), " (",
                   as.Date(h$date, "%Y%m%d"), ")")
    grouped <- vapply(split(text, h$current), paste, collapse = " | ", FUN.VALUE = "")
    hit <- match(out$entrezid, names(grouped))
    label[!is.na(hit)] <- grouped[hit[!is.na(hit)]]
  }
  out$history <- label
  attr(out, "history_source") <- list(
    url = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene_history.gz",
    retrieved = "2026-12-16", organism = org, annotation_date = date)
  out
}

queryGenInfo <- function(id, org, unique, keepNA, hgVersion, fields, add_summary = FALSE) {
  if (is.character(id) && is.null(dim(id))) {
    tokens <- trimws(id)
    variants <- isSnpId(tokens)
    if (any(variants)) {
      if (any(!variants & !is.na(tokens) & nzchar(tokens))) {
        stop("Supply gene IDs and lowercase rsIDs in separate genInfo() calls.", call. = FALSE)
      }
      info <- annotateSnp(id, org = org, hgVersion = hgVersion)
      if (!keepNA) info <- info[info$status == "annotated", , drop = FALSE]
      if (fields == "default") {
        columns <- setdiff(names(info), c("transcript", "feature_type"))
        info <- base::unique(info[columns])
      }
      rownames(info) <- NULL
      return(info)
    }
  }
  org <- mapEnsOrg(tolower(org))
  manifest_url <- sharedAnnotationURL(org, hgVersion)
  if (!is.null(manifest_url)) {
    info <- sharedGenInfo(id, org, unique, keepNA, manifest_url, all_fields = fields == "all",
                          add_summary = add_summary)
  } else {
    snapshot <- speciesAnnotation(org, hgVersion)
    if (is.null(snapshot)) {
      info <- legacyGenInfo(id, org, unique, keepNA, hgVersion, version_note = TRUE,
                            keep_input_type = fields == "default")
    } else {
      info <- querySpeciesAnnotation(snapshot, id, unique, keepNA)
    }
  }

  if (add_summary) {
    if (is.null(manifest_url) && !"summary_source" %in% names(info)) {
      info$summary <- refseqSummary(info)
      if (any(!is.na(info$summary))) {
        attr(info, "summary_source") <- "legacy Genekitr gene annotation"
      }
    }
  }
  if ((add_summary || fields == "all") && org %in% c("hsapiens", "mmusculus") &&
      "entrezid" %in% names(info)) {
    if (!"summary" %in% names(info)) info$summary <- rep(NA_character_, nrow(info))
    info$summary <- fillGeneSummary(info$summary, info$entrezid, org)
  }
  if (fields == "all") return(info)
  columns <- c("symbol", "ensembl", "entrezid", "gene_name", "gene_biotype",
               "chr", "start", "end", "strand")
  if (!is.null(id)) columns <- c("input_id", columns)
  if (add_summary) columns <- c(columns, "summary", intersect("summary_source", names(info)))
  for (column in setdiff(columns, names(info))) {
    info[[column]] <- rep(NA_character_, nrow(info))
  }
  result <- info[columns]
  attr(result, "annotation_version") <- attr(info, "annotation_version")
  attr(result, "mapping_audit") <- attr(info, "mapping_audit")
  if (add_summary) attr(result, "summary_source") <- attr(info, "summary_source")
  result
}

# Preserve distinct gene rows for accessions shared between genes.
legacyLocalOrder <- function(annotation, keytype) {
  values <- as.character(annotation[[keytype]])
  parts <- strsplit(values, ";", fixed = TRUE)
  keys <- trimws(unlist(parts, use.names = FALSE))
  index <- rep.int(seq_along(values), lengths(parts))
  ok <- !is.na(keys) & nzchar(keys)
  if (keytype == "entrezid") ok <- ok & grepl("^[1-9][0-9]*$", keys)
  out <- data.frame(key = keys[ok], rnum = index[ok], stringsAsFactors = FALSE)
  names(out)[1] <- keytype
  unique(out)
}

legacyInputOrder <- function(org, keytype, hgVersion, annotation) {
  tryCatch(getOrder(org, keytype, hgVersion = hgVersion), error = function(e) {
    if (!keytype %in% c("uniprot", "entrezid") || !keytype %in% names(annotation) ||
        !any(!is.na(annotation[[keytype]]) & nzchar(trimws(annotation[[keytype]])))) stop(e)
    index <- legacyLocalOrder(annotation, keytype)
    if (!nrow(index)) stop(e)
    message("Using the loaded annotation for ", keytype, " because the legacy index is unavailable.")
    index
  })
}

legacyGenInfo <- function(id, org, unique, keepNA, hgVersion, version_note = FALSE,
                          keep_input_type = FALSE, keytype = NULL) {
  all <- ensAnno(org, hgVersion = hgVersion, version_note = version_note)
  #--- code ---#
  if (is.null(id)) {
    gene_info <- all
  } else {
    # if id has ensembl version, remove them
    if(all(id %>% stringr::str_detect(.,'ENS'), na.rm = TRUE)) id <- stringr::str_split(id, "\\.", simplify = T)[, 1]
    id <- replace_greek(id)
    if (is.null(keytype)) keytype <- tolower(gentype(id, all, org, hgVersion))

    if(keytype == 'symbol'){
      input_df <- data.frame(input_id = id)
      id2 <- tolower(id)

      ## get ensembl/entrez/uniprot/symbol order
      order_dat <- legacyInputOrder(org, keytype, hgVersion, all) %>%
        dplyr::mutate(!!keytype := tolower(.[[keytype]])) %>%
        dplyr::filter(.data[[keytype]] %in% id2) %>%
        dplyr::arrange(.[[keytype]])

      input_df <- input_df %>%
        dplyr::mutate(rep = tolower(input_id)) %>%
        merge(.,order_dat,by.x = 'rep',by.y = keytype,all.x = T)

      ## extract info from all data frame
      gene_info <- all[input_df$rnum, ] %>%
        dplyr::mutate(input_id = input_df$input_id) %>%
        dplyr::relocate("input_id", .before = everything()) %>%
        dplyr::arrange(match(input_id, id))
    }else{
      ## get ensembl/entrez/uniprot/symbol order
      order_dat <- legacyInputOrder(org, keytype, hgVersion, all) %>%
        dplyr::filter(.data[[keytype]] %in% id) %>%
        dplyr::mutate(!!keytype := factor(.[[keytype]], levels = unique(id))) %>%
        dplyr::arrange(.[[keytype]])

      ## extract info from all data frame
      gene_info <- all[order_dat$rnum, ] %>%
        dplyr::mutate(input_id = order_dat[[keytype]]) %>%
        dplyr::relocate("input_id", .before = everything()) %>%
        merge(., as.data.frame(id),
              by.x = "input_id", by.y = "id",
              all.y = T
        ) %>%
        # dplyr::filter(!duplicated(cbind(input_id, symbol,chr,start,end))) %>%
        dplyr::arrange(input_id)
    }


    if(!is.null(id)){
      ## check one-to-many match
      tomany_id <- names(table(gene_info$input_id))[table(gene_info$input_id) > 1]
      tomany_id <- tomany_id[!tomany_id %in% id[duplicated(id)]]
      if (length(tomany_id) > 0 & length(tomany_id) < 3) {
        message(paste0(
          'Some ID occurs one-to-many match, like "', paste0(tomany_id, collapse = ", "), '"\n'
        ))
      } else if (length(tomany_id) >= 3) {
        message(paste0(
          'Some ID occurs one-to-many match, like "', paste0(tomany_id[1:3], collapse = ", "), '"...\n'
        ))
      }
    }

    # if only keep one, choose the one with minimum NA
    if (unique & length(tomany_id) != 0) {
      sub <- gene_info %>% dplyr::filter(input_id %in% tomany_id)
      other <- gene_info %>% dplyr::filter(!input_id %in% tomany_id)

      # Prefer a human symbol supported by HGNC and an Entrez cross-reference.
      # Annotation-only rows without a target or nomenclature evidence can
      # represent historical names, so they must not displace existing matches.
      if (keytype == "symbol" &&
          all(c("symbol", "hgnc_id", "entrezid") %in% names(sub))) {
        supported_symbol <- !is.na(sub$symbol) &
          tolower(sub$symbol) == tolower(sub$input_id) &
          grepl("^HGNC:[0-9]+$", sub$hgnc_id) &
          grepl("^[0-9]+$", sub$entrezid)
        supported_targets <- unique(sub[supported_symbol, c("input_id", "entrezid"), drop = FALSE])
        target_counts <- table(supported_targets$input_id)
        resolved_symbols <- names(target_counts)[target_counts == 1L]
        sub <- sub[supported_symbol | !sub$input_id %in% resolved_symbols, , drop = FALSE]
      }

      # if has entrezid and ensembl column: with exact symbol > minimal entrezid > assembled chr
      if (all(c("entrezid", "chr") %in% colnames(gene_info))) {
        uniq_order <- sapply(tolower(tomany_id), function(x) {
          # x = 'GPR1-AS'
          # print(x)
          res <- c()
          check <- which(tolower(sub$input_id) == x)

          # FIRST, check NA number
          n_na <- apply(sub[check, ], 1, function(x) sum(is.na(x)))
          if (min(n_na) != max(n_na)) {
            res <- check[which.min(n_na)]
          }else{
            res <- NULL
          }


          # SECOND, check symbol
          if( keytype == 'symbol' && 'symbol' %in% colnames(gene_info) && is.null(res) ){
            sym <- tolower(sub[check, "symbol"])
            if(any(sym%in%x)){
              # first reserve the identical id
              res <- check[which(sym%in%x)]

              # if res length >1
              if(length(res) >1){
                # if id has summary info, it is firstly considered
                if('summary' %in% colnames(sub)){
                  res <- which(!is.na(sub$summary[res]))
                  if(length(res) >1){
                    res <- NULL
                  } else{
                    res = check[res]
                  }
                }else{
                  res <- NULL
                }
              }
            }else{
              res <- NULL
            }
          }

          # SECOND, check entrez & ensembl
          if(is.null(res) | length(res) == 0){
            n_ent <- as.numeric(sub[check, "entrezid"]) %>% stats::na.omit() %>% as.numeric()

            if (!max(n_ent) == min(n_ent)) {
              min_n <- which(n_ent %in% min(n_ent))
              res <- check[min_n]
              if (length(min_n) > 1) {
                # if entrez is same, then check chr
                if (any(grepl("^[0-9]|X|Y.*$", sub[res, "chr"]))) {
                  real_chr <- which(grepl("^[0-9]|X|Y.*$", sub[res, "chr"]))
                  if (length(real_chr) > 1){
                    res <- res[1]
                  }else{
                    res <- res[real_chr]
                  }

                } else {
                  res <- res[1]
                }

              }
            } else {
              res <- check
              if (any(grepl("^[0-9]|X|Y.*$", sub[res,"chr"]))) {
                real_chr <- which(grepl("^[0-9]|X|Y.*$", sub[res, "chr"]))
                if (length(real_chr) > 1){
                  res <- res[real_chr[1]]
                }else{
                  res <- res[real_chr]
                }

              } else {
                res <- check[1]
              }
            }
          }

          return(res)
        }) %>% as.numeric()
      } else {
        # if no entrez or ensembl, then check minimal NA
        uniq_order <- sapply(tolower(tomany_id), function(x) {
          res <- c()
          check <- which(tolower(sub$input_id) == x)

          n_na <- apply(sub[check, ], 1, function(x) sum(is.na(x)))
          if (min(n_na) == max(n_na) & keytype != "entrezid") {
            res <- check[order(as.numeric(tolower(sub$entrezid)[check])) == 1]
          } else if (min(n_na) == max(n_na) & keytype == "entrezid") {
            res <- check[order(as.numeric(tolower(sub$input_id)[check])) == 1]
          } else if (min(n_na) != max(n_na)) {
            res <- check[which.min(n_na)]
          }
          return(res)
        }) %>% as.numeric()
      }


      row.names(sub) <- NULL

      gene_info <- rbind(other, sub[uniq_order, ])
      gene_info <- gene_info[match(id, gene_info$input_id), ]
    } else {
      id <- factor(id, ordered = T, levels = unique(id))
      gene_info$input_id <- factor(gene_info$input_id, ordered = T, levels = unique(id))
      gene_info <- gene_info[order(gene_info$input_id), ]
    }
    }



  # reorder column
  if (!is.null(id)) {
    if (keytype == "symbol") {
      gene_info <- gene_info %>% dplyr::relocate(symbol, .after = input_id)
    } else if (!keep_input_type) {
      gene_info <- gene_info %>% dplyr::select(!all_of(keytype))
    }
  }

  if (!keepNA) {
    gene_info <- gene_info %>%
      dplyr::filter(dplyr::if_any(-input_id, ~ !is.na(.x)))
  }

  # replace back greek letter
  if(!is.null(id)){
    gene_info$input_id = replace_back(gene_info$input_id)
  }

  # convert factor to character
  gene_info[] <- lapply(gene_info, as.character)
  rownames(gene_info) <- NULL
  return(gene_info)
}

replace_greek <-function(id){
  id <- stringr::str_replace_all(id, "\\u03b1", 'alpha')
  id <- stringr::str_replace_all(id, "\\u03b2", 'beta')
  id <- stringr::str_replace_all(id, "\\u03b3", 'gamma')
  id <- stringr::str_replace_all(id, "\\u03b4", 'delta')
  id <- stringr::str_replace_all(id, "\\u03b5", 'epsilon')
  id <- stringr::str_replace_all(id, "\\u03bb", 'lambda')
  id <- stringr::str_replace_all(id, "\\u03ba", 'kappa')
  id <- stringr::str_replace_all(id, "\\u03c3", 'sigma')
}

replace_back <-function(id){
  id <- stringr::str_replace_all(id, 'alpha',  "\\u03b1")
  id <- stringr::str_replace_all(id, 'beta',   "\\u03b2")
  id <- stringr::str_replace_all(id, 'gamma',  "\\u03b3" )
  id <- stringr::str_replace_all(id, 'delta',  "\\u03b4" )
  id <- stringr::str_replace_all(id, 'epsilon', "\\u03b5"  )
  id <- stringr::str_replace_all(id, 'lambda', "\\u03bb"  )
  id <- stringr::str_replace_all(id, 'kappa',  "\\u03ba" )
  id <- stringr::str_replace_all(id, 'sigma',  "\\u03c3" )
}


utils::globalVariables(c(":=", "symbol", "uniprot", "input_id", "symbol", "chr", "start", "end",
                         "strcmpi", "symbol.x", "symbol.y", "symbol_lower", "symbol_upper"))
