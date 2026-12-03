#' Check upstream regulation against perturbation data
#'
#' Find curated human regulators in CollecTRI and check whether perturbing
#' them changed the target's expression in GPSAdb.
#'
#' @param id Human gene symbols. Supply one symbol or a character vector.
#' @param cell Optional cell-line names from GPSAdb. Matching ignores
#'   case and spaces.
#' @param output Use \code{"simple"} for one row per gene and regulator,
#'   or \code{"full"} for one row per matching perturbation experiment.
#' @param padj Adjusted P value cutoff for the GPSAdb query. Defaults to
#'   0.05 and includes values strictly below the cutoff.
#'
#' @return A data frame. The simple table gives the curated direction
#'   and counts of supporting, opposing and other perturbation results.
#'   The full table adds the cell line, perturbation method, log2 fold
#'   change, adjusted P value and GPSAdb dataset ID.
#' @details For a curated activator, lower expression after knockdown,
#'   knockout or CRISPRi supports the curated direction. For a curated
#'   repressor, higher expression supports it. Responses to other methods
#'   and regulators with conflicting curated signs are counted as
#'   \code{other}. Counts describe dataset contrasts. Different contrasts
#'   can use the same samples or study. Binding evidence can help determine
#'   whether the response reflects direct regulation.
#'
#'   GPSAdb returns results below the selected P value cutoff. Zero
#'   results mean no qualifying response was returned in the selected
#'   cell lines. \code{NA} counts mean that the request failed. Source
#'   URLs and query status are stored in the \code{provenance} attribute.
#'   Both sources are queried online.
#' @seealso \code{\link{genExpr}()}
#'   \cr
#'   \href{https://reedliu.github.io/genekitr/reference.html#genreg}{Online function guide}
#' @export
#' @examples
#' \donttest{
#' head(genReg("CDKN1A"))
#' x <- genReg("CDKN1A", cell = "iPSCs", output = "full")
#' subset(x, regulator == "TP53")
#' }
genReg <- function(id, cell = NULL, output = c("simple", "full"), padj = 0.05) {
  output <- match.arg(output)
  if (!is.character(id) || !is.null(dim(id)) || !length(id) || anyNA(id)) {
    stop("Supply one or more human gene symbols.", call. = FALSE)
  }
  genes <- unique(toupper(trimws(id)))
  if (any(!grepl("^[A-Z0-9][A-Z0-9._-]{0,59}$", genes) | !grepl("[A-Z]", genes)) ||
      any(grepl("^ENS[A-Z]*G[0-9]+([.][0-9]+)?$", genes))) {
    stop("Use human gene symbols such as 'CDKN1A'.", call. = FALSE)
  }
  if (!is.null(cell) && (!is.character(cell) || !is.null(dim(cell)) ||
      anyNA(cell) || any(!nzchar(trimws(cell))))) {
    stop("Supply GPSAdb cell-line names such as 'HCT 116'.", call. = FALSE)
  }
  if (!is.numeric(padj) || is.complex(padj) || length(padj) != 1L ||
      !is.finite(padj) || padj <= 0 || padj > 1) {
    stop("'padj' must be a number greater than 0 and at most 1.", call. = FALSE)
  }

  candidates <- regCollectri(genes)
  missing <- setdiff(genes, candidates$gene)
  if (length(missing)) {
    message("No CollecTRI candidates for ", toString(missing), ".")
  }
  targets <- intersect(genes, candidates$gene)
  queries <- setNames(lapply(targets, function(gene) {
    tryCatch(regGpsa(gene, padj), error = function(e) {
      message("GPSAdb query failed for ", gene, ". ", conditionMessage(e))
      NULL
    })
  }), targets)

  experiments <- dplyr::bind_rows(c(list(regGpsaEmpty()), queries))
  if (length(cell)) {
    cell_key <- function(label) gsub("[[:space:]]+", "", toupper(label))
    experiments <- experiments[cell_key(experiments$cell) %in% cell_key(cell), , drop = FALSE]
  }
  full <- dplyr::inner_join(candidates, experiments, by = c("gene", "regulator"))
  loss <- full$perturbation %in% c("Knock_down", "Knock_out", "CRISPRi")
  expected <- unname(c(activation = -1L, repression = 1L)[full$collectri])
  agrees <- sign(full$log2fc) == expected
  full$evidence <- dplyr::case_when(
    !loss | is.na(expected) | full$log2fc == 0 ~ "other",
    agrees ~ "supporting",
    TRUE ~ "opposing"
  )

  queried <- targets[lengths(queries) > 0L]
  if (output == "full") {
    result <- full[order(match(full$gene, genes), full$regulator, full$padj, full$dataset),
                   c("gene", "regulator", "collectri", "evidence", "cell",
                     "method", "log2fc", "padj", "dataset"), drop = FALSE]
  } else {
    counts <- dplyr::summarise(full, supporting = sum(.data$evidence == "supporting"),
                               opposing = sum(.data$evidence == "opposing"),
                               other = sum(.data$evidence == "other"),
                               .by = c("gene", "regulator"))
    result <- dplyr::left_join(candidates, counts, by = c("gene", "regulator"))
    available <- result$gene %in% queried
    for (column in c("supporting", "opposing", "other")) {
      result[[column]][available & is.na(result[[column]])] <- 0L
    }
    result <- result[order(match(result$gene, genes), -result$supporting,
                           result$opposing, result$regulator), , drop = FALSE]
  }
  rownames(result) <- NULL
  attr(result, "provenance") <- list(collectri = "https://omnipathdb.org/",
    gpsadb = "https://gpsadb.gzdlab.com/", retrieved = Sys.Date(),
    padj = padj, cell = cell, queried = queried, unavailable = setdiff(targets, queried))
  result
}

regCollectri <- function(genes) {
  # Keep the direction reported by CollecTRI when OmniPath merges resources.
  base <- "https://omnipathdb.org/interactions"
  batches <- split(genes, (seq_along(genes) - 1L) %/% 20L)
  pairs <- lapply(batches, function(batch) {
    query <- c(datasets = "collectri", resources = "CollecTRI", genesymbols = "1",
               fields = "evidences", loops = "1", targets = paste(batch, collapse = ","))
    response <- curl::curl_fetch_memory(contextQueryURL(base, query),
        handle = curl::new_handle(connecttimeout = 5, timeout = 20))
    if (response$status_code != 200L) {
      stop("CollecTRI query returned HTTP ", response$status_code, ".", call. = FALSE)
    }
    table <- utils::read.delim(text = rawToChar(response$content), quote = "",
                               colClasses = "character", check.names = FALSE)
    if (!all(c("source_genesymbol", "target_genesymbol", "evidences") %in% names(table))) {
      stop("Unexpected CollecTRI response.", call. = FALSE)
    }
    table <- table[table$target_genesymbol %in% batch, , drop = FALSE]
    from_collectri <- function(items) any(vapply(items, function(item) {
      identical(item$dataset, "collectri") && identical(item$resource, "CollecTRI")
    }, logical(1L)))
    signs <- lapply(table$evidences, function(encoded) {
      evidence <- jsonlite::fromJSON(encoded, simplifyVector = FALSE)
      observed <- c(activation = from_collectri(evidence$positive),
                    repression = from_collectri(evidence$negative))
      names(observed)[observed]
    })
    data.frame(gene = rep(table$target_genesymbol, lengths(signs)),
               regulator = rep(table$source_genesymbol, lengths(signs)),
               direction = as.character(unlist(signs, use.names = FALSE)))
  })
  data <- dplyr::bind_rows(pairs)
  dplyr::summarise(data, collectri = if (dplyr::n_distinct(.data$direction) == 1L) {
    .data$direction[1L]
  } else "mixed", .by = c("gene", "regulator"))
}

regGpsaEmpty <- function() {
  data.frame(gene = character(), regulator = character(), cell = character(),
             method = character(), perturbation = character(), log2fc = numeric(),
             padj = numeric(), dataset = character())
}

regGpsa <- function(gene, padj) {
  url <- paste0("https://gpsadb.gzdlab.com/v1/query/gene/", utils::URLencode(gene, reserved = TRUE))
  response <- contextJson(url, c(padj_lt = format(padj, scientific = TRUE, trim = TRUE)), timeout = 15)
  if (!identical(response$symbol, gene) || !isTRUE(response$padjLt == padj)) {
    stop("Unexpected GPSAdb query response.", call. = FALSE)
  }
  if (isTRUE(response$total == 0L) && !length(response$items)) return(regGpsaEmpty())
  rows <- response$items
  required <- c("gene", "geneId", "pbgene", "cellLine", "method", "methodLabel", "logFC", "padj", "dataset")
  if (!is.data.frame(rows) || !isTRUE(nrow(rows) == response$total) ||
      !all(required %in% names(rows)) || !all(rows$gene %in% gene) ||
      length(unique(rows$geneId)) != 1L || any(!is.finite(rows$logFC)) ||
      any(!is.finite(rows$padj) | rows$padj < 0)) {
    stop("GPSAdb returned incomplete or ambiguous gene results.", call. = FALSE)
  }
  table <- unique(data.frame(gene = rows$gene, regulator = rows$pbgene,
      cell = rows$cellLine, method = rows$method, perturbation = rows$methodLabel,
      log2fc = rows$logFC, padj = rows$padj, dataset = rows$dataset, stringsAsFactors = FALSE))
  if (anyDuplicated(table$dataset) || any(!grepl("^D[0-9]+$", table$dataset))) {
    stop("GPSAdb returned ambiguous experiment IDs.", call. = FALSE)
  }
  table[table$padj < padj, , drop = FALSE]
}
