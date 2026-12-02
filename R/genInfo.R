#' Get gene or variant information
#'
#' @param id Gene symbol, Ensembl gene ID, Entrez Gene ID, UniProt accession,
#'   or dbSNP rsID (for example, `"rs429358"`, with a lowercase `rs` prefix).
#'   Use NULL to return gene records for the entire organism.
#' @param org Latin organism shortname from `ensOrg_name`. Default is human.
#' @param unique Logical. When TRUE, prefer a matching human symbol with HGNC support and a unique Entrez target, then use the existing record selection rules. Default is FALSE.
#' @param keepNA If some id has no match at all, keep it or not. Default is TRUE.
#' @param hgVersion Select human genome build version from "v38" (default) and "v19".
#' @param fields Use `"default"` for the same core columns across organisms,
#'   or `"all"` for all fields supplied by the selected reference.
#' @param translate Set to `TRUE` for selected gene IDs to include the available
#'   functional summary and add `gene_name_zh` and `summary_zh` with the local
#'   model configured with \code{setupPubmedModel()}.
#' @importFrom dplyr filter mutate arrange relocate select all_of if_any everything
#' @importFrom rlang .data
#'
#' @return A `data.frame`.
#' @details With \code{options(genekitr.annotation_manifest_url = ...)}, the
#'   default genome build for human, mouse, rat, and zebrafish uses the same
#'   published annotation as \code{transId()}. Mixed gene ID types are accepted,
#'   and \code{unique = TRUE} leaves ambiguous gene assignments unresolved.
#'   Multiple annotation rows can describe a resolved gene. The result has
#'   an \code{annotation_version} attribute.
#'   The default columns include the gene identifiers, name, type, and coordinates.
#'   Missing annotations are returned as NA. Use `fields = "all"` to see fields
#'   such as the functional summary when the selected reference provides them.
#'   Chinese text is generated from the available source annotations. Missing
#'   source text or failed translations yield NA in the corresponding column.
#'
#'   For an rsID query, the default columns include the input, resolved rsID,
#'   assembly, coordinates, alleles, genes, consequences, Ensembl release, and
#'   lookup status. `fields = "all"` adds transcript and feature information.
#'   Run separate queries for gene IDs and rsIDs. The `unique` argument applies
#'   to gene lookups. See \code{annotateSnp()} for annotation sources and statuses.
#'
#' @export
#'
#' @examples
#' \donttest{
#' # example1: input list with fake id and one-to-many mapping id
#' x <- genInfo(id = c(
#'   "MCM10", "CDC20", "S100A9", "MMP1", "BCC7",
#'   "FAKEID", "TP53", "HBD", "NUDT10"
#' ))
#'
#' # example2: statistics of human gene biotypes
#' genInfo(org = "hs") %>%
#'   {
#'     table(.$gene_biotype)
#'   }
#'
#' # example3: use hg19 data
#' x <- genInfo(id = c("TP53","BCC7"), hgVersion = "v19")
#'
#' # example4: search genes with case-insensitive
#' x <- genInfo(id = c("tp53","nc886","FAke","EZh2"), org = "hs", unique = TRUE)
#' # example5: look up variants on GRCh38, GRCh37, and GRCm39
#' genInfo(c("rs429358", "rs630496"))
#' genInfo("rs429358", hgVersion = "v19")
#' genInfo("rs13475749", org = "mouse", fields = "all")
#' }
#'
genInfo <- function(id = NULL,
                    org = "hs",
                    unique = FALSE,
                    keepNA = TRUE,
                    hgVersion = c("v38", "v19"),
                    fields = c("default", "all"),
                    translate = FALSE) {
  #--- args ---#
  hgVersion <- match.arg(hgVersion)
  fields <- match.arg(fields)
  if (!is.logical(translate) || length(translate) != 1L || is.na(translate)) {
    stop("'translate' must be TRUE or FALSE.", call. = FALSE)
  }
  if (translate && is.null(id)) {
    stop("Supply gene IDs to use 'translate = TRUE'.", call. = FALSE)
  }
  if (is.character(id) && is.null(dim(id))) {
    tokens <- trimws(id)
    variants <- isSnpId(tokens)
    if (any(variants)) {
      if (any(!variants & !is.na(tokens) & nzchar(tokens))) {
        stop("Supply gene IDs and lowercase rsIDs in separate genInfo() calls.", call. = FALSE)
      }
      if (translate) stop("'translate = TRUE' requires gene IDs.", call. = FALSE)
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
                          add_summary = translate)
  } else {
    snapshot <- speciesAnnotation(org, hgVersion)
    if (is.null(snapshot)) {
      info <- legacyGenInfo(id, org, unique, keepNA, hgVersion, version_note = TRUE,
                            keep_input_type = fields == "default")
    } else {
      info <- querySpeciesAnnotation(snapshot, id, unique, keepNA)
    }
  }

  if (translate) {
    if (is.null(manifest_url) && !"summary_source" %in% names(info)) {
      info$summary <- refseqSummary(info)
      if (any(!is.na(info$summary))) {
        attr(info, "summary_source") <- "legacy Genekitr gene annotation"
      }
    }
    info <- translateGeneAnnotations(info)
  }
  if (fields == "all") return(info)
  columns <- c("symbol", "ensembl", "entrezid", "gene_name", "gene_biotype",
               "chr", "start", "end", "strand")
  if (!is.null(id)) columns <- c("input_id", columns)
  if (translate) columns <- c(columns, "gene_name_zh", "summary",
                              intersect("summary_source", names(info)), "summary_zh")
  for (column in setdiff(columns, names(info))) {
    info[[column]] <- rep(NA_character_, nrow(info))
  }
  result <- info[columns]
  attr(result, "annotation_version") <- attr(info, "annotation_version")
  attr(result, "mapping_audit") <- attr(info, "mapping_audit")
  if (translate) attr(result, "summary_source") <- attr(info, "summary_source")
  result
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
      order_dat <- getOrder(org, keytype,hgVersion = hgVersion) %>%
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
      order_dat <- getOrder(org, keytype,hgVersion = hgVersion) %>%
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
