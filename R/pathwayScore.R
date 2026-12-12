#' Score pathways in each sample
#'
#' @param expression Numeric matrix with measured features in rows and samples
#'   in columns. Set row names to feature IDs and column names to unique sample
#'   IDs. Use a matrix with finite values and consistent preprocessing across
#'   samples.
#' @param geneset A collection from \pkg{geneset}, a two-column term-to-member
#'   data frame, or a named list of member ID vectors.
#' @param method Scoring algorithm, either \code{"gsva"} or \code{"ssgsea"}.
#' @param min_size,max_size Minimum and maximum number of usable members per
#'   pathway. Set \code{max_size = Inf} to remove the upper size limit.
#' @param kcdf GSVA kernel setting passed to \code{GSVA::gsvaParam()}.
#'   Used by GSVA. See that function for settings for counts and continuous data.
#' @param id_reference Optional single-species table accepted by \code{auditId()}.
#'   Its \code{gene_id} values must use the gene set's ID namespace. For protein
#'   input, supply an appropriate \code{uniprot} or \code{alias} column.
#' @param id_metadata Optional mapping labels accepted by \code{auditId()},
#'   supplied as a named list with \code{source}, \code{release},
#'   \code{organism} or \code{genome_build}.
#'
#' @return A list with a pathway-by-sample matrix in \code{scores},
#'   matched member counts and flags in \code{coverage}, the scored pathways'
#'   \code{members}, per-feature decisions in \code{row_audit}, the ID
#'   \code{mapping}, and calculation settings and input hashes in \code{metadata}.
#' @details With no reference, row IDs are matched directly after trimming
#'   whitespace. With a reference, ambiguous mappings are excluded. All rows
#'   that map to the same member ID are excluded and recorded as
#'   \code{duplicate_gene}. To retain them, summarize those rows using a
#'   documented rule before scoring. GSVA excludes constant rows. Both methods
#'   require at least two usable features and a measured feature outside each
#'   scored pathway. Scores describe samples in the supplied matrix. Use the
#'   appropriate experimental design to test group differences separately.
#' @seealso \code{plotPathwayScore()}, \code{genGSEA()}, \code{auditId()}
#' @examples
#' if (requireNamespace("GSVA", quietly = TRUE)) {
#'   x <- matrix(c(1, 4, 7, 9, 3, 8, 6, 4, 2, 5, 7, 2),
#'               nrow = 4, dimnames = list(LETTERS[1:4], paste0("S", 1:3)))
#'   pathways <- list(Set1 = c("A", "B"), Set2 = c("C", "D"))
#'   fit <- pathwayScore(x, pathways, method = "ssgsea", min_size = 2)
#'   fit$scores
#'   fit$coverage
#' }
#' @export
pathwayScore <- function(expression, geneset, method = c("gsva", "ssgsea"),
                         min_size = 10L, max_size = Inf, kcdf = "auto",
                         id_reference = NULL, id_metadata = list()) {
  method <- match.arg(tolower(method), c("gsva", "ssgsea"))
  kcdf <- match.arg(kcdf, c("auto", "Gaussian", "Poisson", "none"))
  prepared <- preparePathwayScore(expression, geneset, method, min_size, max_size, kcdf,
                                   id_reference, id_metadata)
  values <- prepared$values
  pathways <- prepared$pathways
  matched <- prepared$matched
  matched_size <- lengths(matched)
  covered <- prepared$covered
  mapping <- prepared$mapping
  row_audit <- prepared$row_audit
  if (!any(covered)) {
    stop(sprintf("No pathway can be scored. The largest overlap is %d among %d usable features. Check the ID type and pathway size limits.",
                 max(matched_size), nrow(values)), call. = FALSE)
  }
  if (!requireNamespace("GSVA", quietly = TRUE) ||
      utils::packageVersion("GSVA") < "2.0.0") {
    stop("Install or update GSVA with BiocManager::install('GSVA'). Version 2.0.0 or newer is required.",
         call. = FALSE)
  }

  # Pass all measured features in the scoring matrix, including genes that
  # do not belong to any supplied pathway. They affect sample-level rankings.
  parameters <- if (method == "gsva") {
    GSVA::gsvaParam(values, matched[covered], kcdf = kcdf)
  } else {
    GSVA::ssgseaParam(values, matched[covered])
  }
  scores <- GSVA::gsva(parameters, verbose = FALSE, BPPARAM = BiocParallel::SerialParam())
  if (any(!is.finite(scores))) {
    stop("Scoring produced non-finite values. Check for constant sample profiles or use a different scoring method.",
         call. = FALSE)
  }
  eligible <- names(pathways) %in% rownames(scores)
  coverage <- data.frame(pathway = names(pathways), members = unname(lengths(pathways)),
                         matched = unname(matched_size), scored = eligible,
                         stringsAsFactors = FALSE)
  coverage$fraction <- coverage$matched / pmax(coverage$members, 1L)
  if (is.list(geneset) && !is.null(geneset$geneset_name)) {
    coverage$description <- enrichmentDescriptions(coverage$pathway, geneset$geneset_name)
  }
  removed <- sum(!row_audit$used)
  if (removed) {
    message(removed, " input feature row(s) excluded. See result$row_audit.")
  }
  list(scores = scores, coverage = coverage, members = matched[rownames(scores)],
       row_audit = row_audit, mapping = mapping,
       metadata = list(method = method, gsva_version = as.character(utils::packageVersion("GSVA")),
                       kcdf = if (method == "gsva") kcdf else NULL,
                       min_size = min_size, max_size = max_size, annotation = attr(geneset, "annotation", exact = TRUE),
                       input_sha256 = digest::digest(expression, algo = "sha256"),
                       id_reference_sha256 = if (!is.null(id_reference)) {
                         digest::digest(id_reference, algo = "sha256")
                       },
                       geneset_sha256 = digest::digest(pathways, algo = "sha256")))
}

# Validate and match the inputs for both the preview and the scoring engine.
preparePathwayScore <- function(expression, geneset, method, min_size, max_size = Inf,
                                kcdf = "auto", id_reference = NULL, id_metadata = list()) {
  if (!is.matrix(expression) || !is.numeric(expression) ||
      any(dim(expression) < c(2L, 1L))) {
    stop("Supply a numeric feature-by-sample matrix with at least two features.",
         call. = FALSE)
  }
  samples <- colnames(expression)
  if (is.null(rownames(expression)) || is.null(samples) || anyNA(samples) ||
      any(!nzchar(trimws(samples))) || anyDuplicated(samples)) {
    stop("Supply feature IDs as row names and unique sample IDs as column names.",
         call. = FALSE)
  }
  if (any(!is.finite(expression))) {
    stop("Expression must contain finite values. Resolve and document missing values before scoring.",
         call. = FALSE)
  }
  valid_size <- function(x) {
    is.numeric(x) && !is.complex(x) && length(x) == 1L && !is.na(x) &&
      x >= 1 && x == floor(x)
  }
  if (!valid_size(min_size) || !is.finite(min_size) ||
      !valid_size(max_size) || max_size < min_size) {
    stop("'min_size' and 'max_size' must define a positive whole-number range.",
         call. = FALSE)
  }
  if (method == "gsva" && ncol(expression) < 2L) {
    stop("GSVA requires at least two samples. Use method = 'ssgsea' for one sample.",
         call. = FALSE)
  }
  if (method == "gsva" && kcdf == "Poisson" &&
      any(expression < 0 | expression != floor(expression))) {
    stop("The Poisson kernel requires nonnegative integer counts.", call. = FALSE)
  }

  if (is.data.frame(geneset)) geneset <- list(geneset = geneset)
  if (is.list(geneset) && is.data.frame(geneset[["geneset"]])) {
    pathways <- enrichmentPathways(geneset)$pathways
  } else {
    if (!is.list(geneset) || is.null(names(geneset)) || anyNA(names(geneset)) ||
        any(!nzchar(names(geneset))) || anyDuplicated(names(geneset)) ||
        !all(vapply(geneset, is.atomic, logical(1L)))) {
      stop("Supply a gene-set collection, term-to-member table, or named list of member IDs.",
           call. = FALSE)
    }
    pathways <- lapply(geneset, function(ids) {
      ids <- as.character(ids)
      unique(ids[!is.na(ids) & nzchar(ids)])
    })
  }
  if (!length(pathways)) stop("No pathways supplied.", call. = FALSE)

  mapping <- auditCellIds(rownames(expression), id_reference, id_metadata)
  row_audit <- mapping$mapping
  ids <- row_audit$gene_id
  duplicate <- !is.na(ids) & (duplicated(ids) | duplicated(ids, fromLast = TRUE))
  constant <- rep(FALSE, length(ids))
  if (method == "gsva") {
    constant <- rowSums(expression != expression[, 1L]) == 0L
  }
  used <- !is.na(ids) & !duplicate & !constant
  row_audit$score_status <- ifelse(used, "used", row_audit$status)
  row_audit$score_status[constant & !is.na(ids)] <- "constant"
  row_audit$score_status[duplicate] <- "duplicate_gene"
  row_audit$used <- used

  values <- expression[used, , drop = FALSE]
  rownames(values) <- ids[used]
  if (nrow(values) < 2L) {
    stop("Fewer than two features remain after ID and expression checks.", call. = FALSE)
  }
  matched <- lapply(pathways, intersect, y = rownames(values))
  matched_size <- lengths(matched)
  covered <- matched_size >= min_size & matched_size <= max_size &
    matched_size < nrow(values)
  list(values = values, pathways = pathways, matched = matched, covered = covered,
       mapping = mapping, row_audit = row_audit)
}
