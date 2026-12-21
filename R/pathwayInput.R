# Translate common differential-expression results to the original matrix contract.
pathwayInput <- function(x, kegg) {
  if (is.numeric(x) && is.null(dim(x)) && !is.null(names(x))) {
    x <- data.frame(gene = names(x), log2FC = unname(x))
  }
  if (inherits(x, "DESeqResults")) x <- as.data.frame(x)
  if (inherits(x, "TopTags")) x <- x$table
  if (!is.data.frame(x) || !nrow(x))
    stop("Supply a differential expression table, a named log2FC vector or a matrix.", call. = FALSE)

  nm <- tolower(gsub("[ ._-]", "", names(x)))
  pick <- function(keys, role) {
    hits <- which(nm %in% keys)
    if (length(hits) > 1L)
      stop("Keep one ", role, " column. Found ", paste(names(x)[hits], collapse = ", "), ".", call. = FALSE)
    if (length(hits)) x[[hits]]
  }
  gene <- pick(c("gene", "symbol", "genesymbol", "geneid", "entrez", "entrezid", "keggid"), "gene")
  if (is.null(gene) && .row_names_info(x) > 0L) gene <- rownames(x)
  if (is.null(gene)) stop("Supply a gene column or gene IDs as row names.", call. = FALSE)
  effect <- pick(c("log2fc", "log2foldchange", "logfc", "avglog2fc", "lfc"), "log2FC")
  adjusted <- pick(c("padj", "padjust", "padjusted", "adjpval", "adjpvalue", "fdr", "pvaladj",
                     "adjustedpvalue", "adjustedp"), "adjusted P")
  group <- pick(c("contrast", "comparison", "group", "cluster"), "comparison")
  if (is.null(group)) group <- rep("log2FC", nrow(x))
  if (!is.numeric(effect) || !is.null(dim(effect)))
    stop("Supply a numeric log2FC, log2FoldChange, logFC or avg_log2FC column.", call. = FALSE)
  if (!is.null(adjusted) && (!is.numeric(adjusted) || !is.null(dim(adjusted))))
    stop("The adjusted P column must be numeric.", call. = FALSE)
  if (is.list(gene) || is.list(group) || !is.null(dim(gene)) || !is.null(dim(group)))
    stop("Use one gene and one comparison per row.", call. = FALSE)
  gene <- trimws(as.character(gene))
  group <- trimws(as.character(group))
  if (anyNA(gene) || anyNA(group) || any(!nzchar(gene)) || any(!nzchar(group)))
    stop("Fill in missing gene IDs and comparison labels.", call. = FALSE)
  ids <- unique(gene)
  groups <- unique(group)
  if (kegg && length(groups) > 6L) stop("Select up to six contrasts for a KEGG pathway.")
  pos <- match(gene, ids) + (match(group, groups) - 1) * length(ids)
  dup <- anyDuplicated(pos)
  if (dup)
    stop("Use one row per gene and comparison. Duplicate: ", gene[dup], " / ", group[dup],
         ". For multiple comparisons supply a contrast column.", call. = FALSE)
  wide <- function(values) {
    if (is.null(values)) return(NULL)
    m <- matrix(NA_real_, length(ids), length(groups), dimnames = list(ids, groups))
    m[pos] <- values
    m
  }
  list(x = wide(effect), padj = wide(adjusted))
}
