#' Map microarray probes to gene IDs
#'
#' Convert probe identifiers before joining expression data to gene annotations.
#' @param id Probe IDs. Omit to list platform IDs for the selected species.
#' @param transTo Transform to what type. User could select one or more from
#' "symbol", "entrez", "ensembl" or "uniprot."
#' @param org Species. Use \code{human}, \code{mouse} or \code{rat}.
#' @param platform Probe platform ID. Omit to detect the platform, or copy an
#'   ID from the \code{platform} column of \code{transProbe(org = ...)}.
#'
#' @importFrom dplyr all_of filter select relocate everything pull rename group_by full_join distinct
#' @importFrom tidyr separate_rows fill
#' @importFrom rlang .data
#'
#' @return A data frame with the probe ID and requested gene identifier columns. Use the
#'   probe column to join the mapping back to the original expression table.
#'   With no probe IDs supplied, returns one row per platform. The human
#'   platform catalog is included in the package. Mouse and rat lookups need
#'   an available species probe reference.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#transprobe}{Online function guide}
#' @export
#' @examples
#' \donttest{
#' transProbe(org = "human")
#' transProbe(c("202763_at", "201746_at"), "symbol", org = "human")
#' }

transProbe <- function(id = NULL,
                       transTo,
                       org = "human",
                       platform = NULL) {

  #--- args ---#
  if (org %in% c("hg", "human", "hsa", "hs")) org <- "hsapiens"
  if (org %in% c("mm", "mouse")) org <- "mmusculus"
  if (org %in% c("rn", "rat")) org <- "rnorvegicus"

  if (is.null(id)) {
    if (identical(org, "hsapiens")) {
      platforms <- hsapiens_probe_data()$Platform
      rm(hsapiens_probe_platform, envir = .genekitrEnv)
      return(data.frame(platform = unique(as.character(platforms))))
    }
    probe_dat <- probAnno(org)
    return(data.frame(platform = setdiff(names(probe_dat), "ensembl")))
  }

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

  probe_dat <- probAnno(org)
  platforms <- setdiff(names(probe_dat), "ensembl")
  guide <- paste0("transProbe(org = '", org, "')")

  # get platform
  if (is.null(platform)) {
    platform <- which.max(apply(probe_dat[platforms], 2, function(x) {
      sum(id %in% x)
    })) %>% names()
    message("Detected probe platform: ", platform, ". Run ", guide, " for platform IDs.")
  } else {
    platform <- disInput(platform, "platform")
    if (length(platform) != 1L) {
      stop("Choose one platform ID. Run ", guide, " for platform IDs.", call. = FALSE)
    }
    platform <- biosampleMatch(platform, platforms, "probe platform", guide)
  }

  # first get ensembl probe data
  ens_res <- probe_dat[, c("ensembl", platform)] %>%
    tidyr::separate_rows(dplyr::all_of(platform), sep = "; ") %>%
    dplyr::filter(.data[[platform]] %in% id) %>%
    dplyr::select(ensembl, dplyr::all_of(platform)) %>%
    stats::setNames(c("ensembl", "probe_id")) %>%
    dplyr::relocate(probe_id, .before = dplyr::everything())

  ens_res <- merge(data.frame(probe_id = id), ens_res, by = "probe_id", all.x = T)
  ens_res <- ens_res[match(id, ens_res$probe_id), ]

  # for those nomatched ids, try bioconductor annotation package (human only)
  if (org == "hsapiens") {
    prob_plats <- hsapiens_probe_data()
    bioc_pkg <- prob_plats %>%
      dplyr::filter(Platform %in% platform) %>%
      dplyr::pull(Bioc_anno)
    rm(hsapiens_probe_platform, envir = .genekitrEnv)

    na_id <- ens_res[is.na(ens_res$ensembl), "probe_id"]
    if (length(na_id) > 0 && length(bioc_pkg) == 1 && !is.na(bioc_pkg)) {
      if (requireNamespace("AnnotationDbi", quietly = TRUE) && requireNamespace(bioc_pkg, quietly = TRUE)) {
        add_res <- get_bioc_probe(na_id, to_type = "ensembl", bioc_pkg) %>%
          dplyr::rename(ensembl = ensembl_id)

        ens_res <- suppressMessages(dplyr::full_join(ens_res, add_res)) %>%
          dplyr::group_by(probe_id) %>%
          tidyr::fill(-probe_id, .direction = "downup") %>%
          dplyr::distinct() %>%
          dplyr::ungroup()
      } else {
        message(paste0(length(na_id), ' probe ids have no match, please install "', bioc_pkg,
                       '" to get more matches:\nBiocManager::install("', bioc_pkg, '")'))
      }
    }
  }

  # trans to other types
  if (any(transTo %in% c("entrezid", "symbol", "uniprot"))) {
    type2 <- transTo[transTo %in% c("entrezid", "symbol", "uniprot")]
    new_dat <- suppressMessages(transId(stats::na.omit(ens_res$ensembl),
      transTo = type2,
      org = org, unique = T, keepNA = T
    )) %>%
      dplyr::rename(ensembl = input_id)
    res <- merge(ens_res, new_dat, by = "ensembl", all.x = T, all.y = F) %>%
      dplyr::relocate(probe_id, .before = dplyr::everything())
    res <- res[match(id, res$probe_id), ]
    if (!"ensembl" %in% transTo) {
      res <- res %>% dplyr::select(-ensembl)
    }
  } else {
    res <- ens_res
  }

  return(res)
}


get_bioc_probe <- function(id, to_type, bioc_pkg) {
  to_type <- sapply(tolower(to_type), function(x) {
    if (grepl(x, "entrezid")) x <- "ENTREZID"
    if (grepl(x, "ensemblid")) x <- "ENSEMBL"
    if (grepl(x, "symbolid")) x <- "SYMBOL"
    if (grepl(x, "uniprot")) x <- "UNIPROT"
    return(x)
  }) %>% as.character()

  if (!requireNamespace(bioc_pkg, quietly = TRUE)) {
    stop(paste0('Please firstly install ',bioc_pkg,':\n',
                'BiocManager::install("',bioc_pkg,'")'), call. = FALSE)
  }

  bioc_dat <- AnnotationDbi::toTable(
    eval(parse(text = paste(bioc_pkg, "::", gsub(".db", "", bioc_pkg), to_type, sep = "")))
  ) %>%
    dplyr::filter(probe_id %in% id)

  return(bioc_dat)
}
