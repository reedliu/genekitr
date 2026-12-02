#' Import enrichment results for plotting
#'
#' @param x An enrichment result table, a supported R result object, or a
#'   local CSV, TSV or text file. Broad GSEA report files can also use the
#'   original tab-delimited XLS extension. Supply one Enrichr library at a
#'   time, for example `enrichr_result[["GO_Biological_Process_2023"]]`.
#' @param source Tool used to produce the result. The default recognizes
#'   distinct column names and supported object classes. Use `"panther"` for
#'   a PANTHER report with a metadata preamble.
#'
#' @return A data frame with the tool's original columns and standardized
#'   plot fields. The `enrichment_source` attribute records the detected tool
#'   and method. For ORA, pass the table to `plotEnrich()` and select available metrics.
#' @details Supported inputs include clusterProfiler, DOSE and ReactomePA
#'   `enrichResult`, `compareClusterResult` and `gseaResult` objects,
#'   g:Profiler `gost()` results and exports with API column names, Enrichr
#'   library results, fgsea, Broad GSEA summary reports, PANTHER and ShinyGO.
#'   Missing statistics and gene members are left unavailable. For enrichment
#'   curves use a result with the original signed ranking and term membership.
#' @export
#' @examples
#' x <- data.frame(Term = "Immune response", Overlap = "12/82",
#'                 `Adjusted P-value` = .003, check.names = FALSE)
#' importEnrich(x)
importEnrich <- function(x, source = c("auto", "clusterProfiler", "gprofiler",
                                      "enrichr", "fgsea", "gsea", "panther", "shinygo")) {
  source <- match.arg(source)
  if (is.list(x) && !is.data.frame(x) && is.data.frame(x$result)) x <- x$result
  from_file <- is.character(x) && length(x) == 1L && !is.na(x)
  cp_classes <- c("enrichResult", "compareClusterResult", "gseaResult")
  if (inherits(x, cp_classes) && source == "auto") source <- "clusterProfiler"

  if (from_file) {
    if (!file.exists(x) || dir.exists(x)) stop("Enrichment file does not exist.", call. = FALSE)
    if (source == "panther" || (source == "auto" && isPantherText(x))) {
      x <- importPanther(x)
      source <- "panther"
    } else {
      read_table <- if (tolower(tools::file_ext(x)) == "csv") utils::read.csv else utils::read.delim
      x <- read_table(x, check.names = FALSE, quote = "\"", comment.char = "",
                      fileEncoding = "UTF-8-BOM")
    }
  } else if (inherits(x, cp_classes)) {
    x <- as.data.frame(x)
  }
  if (!is.data.frame(x) || anyDuplicated(names(x))) {
    stop("Supply a result table with distinct column names or a supported result object.",
         call. = FALSE)
  }

  x <- as.data.frame(x)
  original <- x
  keys <- gsub("[^a-z0-9]", "", tolower(names(x)))
  has <- function(...) all(c(...) %in% keys)
  if (source == "auto") {
    source <- if (has("native", "intersectionsize", "termsize") ||
                  has("termid", "intersectionsize", "termsize")) {
      "gprofiler"
    } else if (has("term", "overlap", "adjustedpvalue") || has("term", "combinedscore", "genes")) {
      "enrichr"
    } else if (has("pathway", "nes", "padj", "size")) {
      "fgsea"
    } else if (has("name", "nes", "fdrqval")) {
      "gsea"
    } else if (has("ontologycode", "pathway", "ngenes", "pathwaygenes")) {
      "shinygo"
    } else if (has("id", "description") && (has("generatio", "bgratio") || has("nes"))) {
      "clusterProfiler"
    } else {
      stop("Unrecognized enrichment columns. Set 'source' to the tool that produced the result.",
           call. = FALSE)
    }
  }

  col <- function(...) {
    i <- match(c(...), keys, nomatch = 0L)
    if (any(i > 0L)) original[[i[i > 0L][1L]]]
  }
  number <- function(...) {
    value <- col(...)
    if (is.null(value)) return(rep(NA_real_, nrow(x)))
    suppressWarnings(as.numeric(as.character(value)))
  }
  method <- "ORA"
  if (source == "enrichr") {
    x$ID <- x$Description <- col("term")
    overlap <- col("overlap")
    if (!is.null(overlap)) {
      x$RichFactor <- parseGeneRatio(overlap)
      x$Count <- suppressWarnings(as.numeric(sub("/.*$", "", overlap)))
    }
    x$p.adjust <- number("adjustedpvalue")
    if (has("pvalue")) x$pvalue <- number("pvalue")
    if (has("genes")) {
      x$geneID <- gsub(";[[:space:]]*", "/", col("genes"))
      if (is.null(x$Count)) {
        x$Count <- lengths(strsplit(x$geneID, "/", fixed = TRUE))
        x$Count[is.na(x$geneID) | !nzchar(trimws(x$geneID))] <- NA_integer_
      }
    }
  } else if (source == "gprofiler") {
    x$ID <- col("native", "termid")
    x$Description <- col("termname", "name")
    x$Count <- number("intersectionsize")
    x$RichFactor <- x$Count / number("termsize")
    # gost() supplies the corrected value in p_value.
    x$p.adjust <- number("pvalue", "adjustedpvalue")
    if (has("intersection")) x$geneID <- gsub(",[[:space:]]*", "/", col("intersection"))
  } else if (source == "shinygo") {
    x$ID <- col("ontologycode")
    x$Description <- col("pathway")
    x$Count <- number("ngenes")
    x$RichFactor <- x$Count / number("pathwaygenes")
    x$FoldEnrich <- number("foldenrichment")
    x$qvalue <- number("enrichmentfdr")
    if (has("genes")) x$geneID <- gsub("[[:space:]]+", "/", trimws(col("genes")))
  } else if (source %in% c("fgsea", "gsea")) {
    method <- "GSEA"
    x$ID <- x$Description <- col("pathway", "name")
    x$NES <- number("nes")
    x$pvalue <- number("pval", "nompval")
    x$setSize <- number("size", "setsize")
    if (source == "fgsea") x$p.adjust <- number("padj")
    if (source == "gsea") x$qvalue <- number("fdrqval")
    leading <- col("leadingedge")
    if (is.list(leading)) {
      x$core_enriched_geneID <- vapply(leading, paste, character(1L), collapse = "/")
      x$core_enriched_count <- lengths(leading)
    }
  } else if (source == "clusterProfiler") {
    if (has("nes")) {
      method <- "GSEA"
      x$core_enriched_geneID <- col("coreenrichment", "coreenrichedgeneid")
      if (!is.null(x$core_enriched_geneID)) {
        x$core_enriched_count <- lengths(strsplit(x$core_enriched_geneID, "/", fixed = TRUE))
        missing <- is.na(x$core_enriched_geneID) | !nzchar(x$core_enriched_geneID)
        x$core_enriched_count[missing] <- NA_integer_
      }
    } else {
      x <- calcFoldEnrich(x)
      if (has("generatio", "bgratio")) {
        x$GeneRatio <- parseGeneRatio(col("generatio"))
        x$BgRatio <- parseGeneRatio(col("bgratio"))
        term_size <- suppressWarnings(as.numeric(sub("/.*$", "", col("bgratio"))))
        if (any(grepl("/", col("bgratio"), fixed = TRUE)) && has("count")) {
          x$RichFactor <- ifelse(grepl("/", col("bgratio"), fixed = TRUE),
                                 number("count") / term_size, NA_real_)
        }
      }
    }
  }

  if (!all(c("ID", "Description") %in% names(x)) || (nrow(x) &&
      (anyNA(x$ID) || any(!nzchar(trimws(x$ID)))))) {
    stop("Could not find term IDs and descriptions for ", source, ".", call. = FALSE)
  }
  for (field in intersect(c("pvalue", "p.adjust", "qvalue"), names(x))) {
    value <- suppressWarnings(as.numeric(as.character(x[[field]])))
    value[!is.finite(value) | value < 0 | value > 1] <- NA_real_
    x[[field]] <- value
  }
  attr(x, "enrichment_source") <- list(tool = source, method = method)
  x
}

isPantherText <- function(file) {
  if (!tolower(tools::file_ext(file)) %in% c("txt", "tsv", "csv")) return(FALSE)
  lines <- readLines(file, n = 16L, warn = FALSE)
  any(grepl("PANTHER (Overrepresentation|Enrichment) Test|REFLIST.*\\([0-9]+\\)",
            lines, ignore.case = TRUE))
}
