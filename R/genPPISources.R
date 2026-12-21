ppiBioGRID <- local({
  cache <- new.env(parent = emptyenv())
  function(org) {
    release <- "5.0.264"
    name <- paste0("biogrid-", release, "-", org, ".tsv.gz")
    directory <- getOption("genekitr.ppi_biogrid_dir",
                          file.path(tools::R_user_dir("genekitr", "cache"), "ppi"))
    path <- file.path(directory, name)
    cached <- cache[[path]]
    if (!is.null(cached)) return(cached)
    sha <- c(human = "332cb7bc9c470d2f8e7e05ea66c3d505acd0e413f9a08d60062673a8d03e5ba8",
             mouse = "c95039d1f65bb123f2363326a21e0a006bf3a5928771d95155aa9f1e5731da0c")[[org]]
    url <- paste0("https://github.com/reedliu/genekitr/releases/download/ppi-biogrid-", release, "/", name)
    valid <- function(file) file.exists(file) &&
      identical(digest::digest(file = file, algo = "sha256"), sha)
    if (!valid(path)) {
      dir.create(directory, recursive = TRUE, showWarnings = FALSE)
      temporary <- tempfile(tmpdir = directory)
      on.exit(unlink(temporary), add = TRUE)
      size <- if (org == "human") "17 MB" else "1 MB"
      message("Downloading the BioGRID ", release, " snapshot for ", org, " (", size, ").")
      for (attempt in seq_len(2L)) {
        response <- tryCatch(curl::curl_fetch_disk(url, temporary,
          curl::new_handle(connecttimeout = 8L, timeout = 55L)), error = identity)
        if (!inherits(response, "error") && response$status_code == 200L && valid(temporary)) break
      }
      if (!valid(path) && (!valid(temporary) || !file.rename(temporary, path)) && !valid(path)) {
        stop("Could not download or verify BioGRID ", release, ". Source: ", url, call. = FALSE)
      }
    }
    table <- utils::read.delim(path, colClasses = "character", na.strings = "",
                              quote = "\"", comment.char = "")
    if (!identical(names(table), names(ppiEmpty()))) {
      stop("Unexpected BioGRID snapshot format.", call. = FALSE)
    }
    attr(table, "provenance") <- list(release = release, sha256 = sha, url = url,
      upstream = paste0("https://downloads.thebiogrid.org/BioGRID/Release-Archive/BIOGRID-", release, "/"))
    cache[[path]] <- table
    table
  }
})

ppiIntAct <- local({
  cache <- new.env(parent = emptyenv())
  function(gene, org) {
    # Search the public IntAct portal and confirm exact participants in the returned records.
    if (!grepl("^[A-Za-z0-9._-]+$", gene)) stop("Unsupported IntAct gene symbol: ", gene, call. = FALSE)
    key <- paste(org, gene)
    cached <- cache[[key]]
    if (!is.null(cached)) return(cached)
    endpoint <- "https://www.ebi.ac.uk/intact/ws/interaction/list/body"
    page_size <- 100L
    start <- 0L
    records <- list()
    repeat {
      request <- jsonlite::toJSON(list(query = paste0('"', gene, '"'), page = start %/% page_size,
        pageSize = page_size, start = start, length = page_size, draw = 1L), auto_unbox = TRUE)
      for (attempt in seq_len(2L)) {
        handle <- curl::new_handle(postfields = as.character(request), connecttimeout = 6L, timeout = 18L)
        curl::handle_setheaders(handle, "Content-Type" = "application/json")
        response <- tryCatch(curl::curl_fetch_memory(endpoint, handle), error = identity)
        if (!inherits(response, "error") && response$status_code == 200L) break
      }
      if (inherits(response, "error")) stop(conditionMessage(response), call. = FALSE)
      if (response$status_code != 200L) stop("IntAct returned HTTP ", response$status_code, call. = FALSE)
      payload <- jsonlite::fromJSON(rawToChar(response$content), simplifyVector = FALSE)
      page <- payload$data
      total <- payload$recordsFiltered
      if (length(total) != 1L || !is.numeric(total) || !is.finite(total) || total < 0L ||
          !is.list(page) || (!length(page) && start < total)) {
        stop("IntAct returned an incomplete search response.", call. = FALSE)
      }
      records <- c(records, page)
      start <- start + length(page)
      if (start >= total) break
      if (length(page) != page_size) stop("IntAct returned an incomplete page.", call. = FALSE)
    }
    # Detect occasional unstable server pagination before reporting completeness.
    keys <- vapply(records, function(record) ppiField(record, "binaryInteractionId"), character(1L))
    if (anyNA(keys) || anyDuplicated(keys)) stop("IntAct returned overlapping search pages.", call. = FALSE)
    rows <- ppiIntActRecords(records, gene, org)
    attr(rows, "provenance") <- list(retrieved = as.character(Sys.Date()), url = endpoint,
                                    license = "https://creativecommons.org/licenses/by/4.0/")
    cache[[key]] <- rows
    rows
  }
})

ppiField <- function(record, field) {
  x <- record[[field]]
  if (length(x) == 1L && !is.na(x) && nzchar(x)) as.character(x) else NA_character_
}

ppiIntActRecords <- function(records, gene, org) {
  tax <- c(human = 9606L, mouse = 10090L)[[org]]
  types <- c("MI:0407" = "Direct interaction", "MI:0915" = "Physical association",
             "MI:0914" = "Association")
  selected <- lapply(records, function(record) {
    if (!isTRUE(record$taxIdA == tax && record$taxIdB == tax) ||
        !identical(record$typeMIA, "MI:0326") || !identical(record$typeMIB, "MI:0326") ||
        !identical(record$negative, FALSE)) return(NULL)
    evidence <- unname(types[ppiField(record, "typeMIIdentifier")])
    if (is.na(evidence)) return(NULL)
    expansion <- ppiField(record, "expansionMethod")
    if (!is.na(expansion) && evidence == "Direct interaction") evidence <- "Physical association"
    symbol <- vapply(c("moleculeA", "moleculeB"), function(side) ppiField(record, side), character(1L))
    if (!toupper(gene) %in% toupper(symbol)) return(NULL)
    protein <- vapply(c("idA", "idB"), function(side) {
      id <- ppiField(record, side)
      if (isTRUE(grepl(" \\(uniprotkb\\)$", id))) sub(" .*", "", id) else NA_character_
    }, character(1L))
    symbol[is.na(symbol)] <- protein[is.na(symbol)]
    record_id <- ppiField(record, "ac")
    if (anyNA(symbol) || is.na(record_id)) return(NULL)
    pmid <- ppiField(record, "publicationPubmedIdentifier")
    if (!isTRUE(grepl("^[0-9]+$", pmid))) pmid <- NA_character_
    data.frame(gene_a = symbol[[1L]], gene_b = symbol[[2L]], protein_a = protein[[1L]],
      protein_b = protein[[2L]], source = "IntAct", imported_from = ppiField(record, "sourceDatabase"),
      evidence = evidence, method = ppiField(record, "detectionMethod"),
      pmid = pmid, record_id = record_id,
      host = ppiField(record, "hostOrganism"), expansion = expansion,
      mutant = ppiField(record, "affectedByMutation"))
  })
  dplyr::bind_rows(c(list(ppiEmpty()), selected))
}
