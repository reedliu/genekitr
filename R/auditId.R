#' Audit gene identifier mappings without silently resolving ambiguity
#'
#' Match each input independently against an explicit annotation snapshot.
#' Exact identifiers take precedence over aliases under the strict policy.
#' Ambiguous preferred matches remain unresolved. Existing conversion functions
#' are not changed by this opt-in interface.
#'
#' @param id Character vector of identifiers. Numeric Entrez IDs are accepted.
#' @param reference Data frame containing a nonempty canonical \code{gene_id}
#'   column and one or more of \code{symbol}, \code{entrezid}, \code{ensembl},
#'   \code{uniprot}, \code{alias}, \code{ncbi_alias}, \code{ensembl_alias}.
#'   Repeated rows for a gene are allowed. Identifier and alias columns may
#'   contain semicolon-separated values. Use a single species per reference.
#' @param input_type One of \code{"auto"}, \code{"symbol"}, \code{"entrezid"},
#'   \code{"ensembl"}, or \code{"uniprot"}. Auto searches all namespaces per input.
#' @param policy \code{"strict"} selects a single preferred canonical gene only;
#'   \code{"all"} selects all candidates and leaves multi-target mapping rows
#'   unresolved. All evidence is retained under either policy.
#' @param ignore_case Logical. Ignore case for symbols and aliases. Ensembl and
#'   UniProt identifiers are normalized to upper case.
#' @param source,release,organism,genome_build Optional scalar provenance labels.
#'   Missing labels remain unknown; a genome build is not a database release.
#'
#' @return A list with \code{mapping} (one row per original input),
#'   \code{candidates} (candidate evidence including reference row numbers),
#'   \code{summary}, and \code{metadata}. \code{selected} marks candidates allowed
#'   by the policy, not proof of biological correctness.
#'
#' @details Reference \code{gene_id} defines gene identity and must be curated by
#'   the caller. Aliases of families or complexes should not be assigned a unique
#'   gene without evidence. Ensembl gene version suffixes are removed for matching,
#'   while the original input is preserved. No online lookup, symbol repair, or
#'   downstream score aggregation is performed. Target collisions flag distinct
#'   input strings resolving to the same gene; repeated identical inputs are
#'   reported separately.
#' @export
#'
#' @examples
#' ref <- data.frame(
#'   gene_id = c("gene-A", "gene-B"),
#'   symbol = c("GENEA", "GENEB"),
#'   alias = c("OLD_A; SHARED", "SHARED")
#' )
#' audit <- auditId(c("GENEA", "OLD_A", "SHARED", "UNKNOWN", "GENEA"), ref)
#' audit$mapping
#' audit$candidates
auditId <- function(id, reference,
                    input_type = c("auto", "symbol", "entrezid", "ensembl", "uniprot"),
                    policy = c("strict", "all"),
                    ignore_case = TRUE,
                    source = NA_character_, release = NA_character_,
                    organism = NA_character_, genome_build = NA_character_) {
  input_type <- match.arg(input_type)
  policy <- match.arg(policy)
  if (!(is.character(id) || is.numeric(id)) || !is.null(dim(id))) {
    stop("'id' must be a character or numeric vector.", call. = FALSE)
  }
  if (!is.logical(ignore_case) || length(ignore_case) != 1L || is.na(ignore_case)) {
    stop("'ignore_case' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.data.frame(reference) || anyDuplicated(names(reference)) ||
      !"gene_id" %in% names(reference)) {
    stop("'reference' must have unique column names and a 'gene_id' column.", call. = FALSE)
  }
  scalar_label <- function(x, name) {
    if (!is.character(x) || length(x) != 1L) {
      stop(paste0("'", name, "' must be a scalar character label or NA_character_."),
           call. = FALSE)
    }
    x
  }
  source <- scalar_label(source, "source")
  release <- scalar_label(release, "release")
  organism <- scalar_label(organism, "organism")
  genome_build <- scalar_label(genome_build, "genome_build")
  exact_types <- c("symbol", "entrezid", "ensembl", "uniprot")
  alias_types <- c("alias", "ncbi_alias", "ensembl_alias")
  fields <- intersect(c(exact_types, alias_types), names(reference))
  if (!length(fields)) {
    stop("'reference' needs at least one identifier or alias column.", call. = FALSE)
  }
  for (field in c("gene_id", fields)) {
    x <- reference[[field]]
    if (!(is.atomic(x) || is.factor(x)) || !is.null(dim(x))) {
      stop(paste0("Reference column '", field, "' must be an atomic vector."),
           call. = FALSE)
    }
  }
  gene_ids <- trimws(as.character(reference$gene_id))
  if (anyNA(gene_ids) || any(!nzchar(gene_ids))) {
    stop("Every reference row must have a nonempty 'gene_id'.", call. = FALSE)
  }
  original <- as.character(id)
  clean <- trimws(original)
  normalize <- function(x, type) {
    x <- trimws(x)
    if (type == "ensembl") {
      x <- toupper(x)
      versioned <- !is.na(x) & grepl("^ENS[A-Z]*G[0-9]+\\.[0-9]+$", x)
      x[versioned] <- sub("\\.[0-9]+$", "", x[versioned])
    } else if (type == "uniprot") {
      x <- toupper(x)
    } else if (ignore_case && type %in% c("symbol", "alias")) {
      x <- tolower(x)
    }
    x
  }

  # Index reference tokens once; repeated queries reuse their evidence.
  evidence <- data.frame(reference_row_id = integer(), candidate_gene_id = character(),
                         candidate_symbol = character(), matched_value = character(),
                         match_type = character(), priority = integer(),
                         stringsAsFactors = FALSE)
  lookup <- new.env(hash = TRUE, parent = emptyenv())
  for (field in fields) {
    type <- if (field %in% alias_types) "alias" else field
    tokens <- strsplit(as.character(reference[[field]]), ";", fixed = TRUE)
    sizes <- lengths(tokens)
    rows <- rep(seq_len(nrow(reference)), sizes)
    values <- trimws(unlist(tokens, use.names = FALSE))
    keep <- !is.na(values) & nzchar(values)
    rows <- rows[keep]
    values <- values[keep]
    if (!length(rows)) next
    symbols <- if ("symbol" %in% names(reference)) {
      as.character(reference$symbol[rows])
    } else {
      rep(NA_character_, length(rows))
    }
    block <- data.frame(reference_row_id = rows,
                        candidate_gene_id = gene_ids[rows],
                        candidate_symbol = symbols,
                        matched_value = values,
                        match_type = if (type == "alias") field else paste0("exact_", type),
                        priority = if (type == "alias") 2L else 1L,
                        stringsAsFactors = FALSE)
    keys <- paste(type, normalize(values, type), sep = "\r")
    offsets <- seq_len(nrow(block)) + nrow(evidence)
    evidence <- rbind(evidence, block)
    groups <- split(offsets, keys)
    group_names <- names(groups)
    for (j in seq_along(groups)) {
      key <- group_names[j]
      old <- get0(key, envir = lookup, inherits = FALSE, ifnotfound = integer())
      assign(key, c(old, groups[[j]]), envir = lookup)
    }
  }

  mapping <- data.frame(input_row_id = seq_along(original), input_id = original,
                        normalized_input = clean, gene_id = rep(NA_character_, length(id)),
                        status = rep("unmatched", length(id)),
                        candidate_count = integer(length(id)),
                        preferred_candidate_count = integer(length(id)),
                        selection_reason = rep("No reference match.", length(id)),
                        duplicated_input = duplicated(original) |
                          duplicated(original, fromLast = TRUE),
                        target_collision = rep(FALSE, length(id)),
                        stringsAsFactors = FALSE)
  candidates <- cbind(
    data.frame(input_row_id = integer(), input_id = character(),
               stringsAsFactors = FALSE),
    evidence[FALSE, , drop = FALSE],
    data.frame(preferred = logical(), selected = logical(),
               stringsAsFactors = FALSE)
  )
  query_types <- if (input_type == "auto") exact_types else input_type
  if (input_type %in% c("auto", "symbol")) query_types <- c(query_types, "alias")
  cached <- new.env(hash = TRUE, parent = emptyenv())
  candidate_blocks <- vector("list", length(id))
  for (i in seq_along(original)) {
    if (is.na(clean[i]) || !nzchar(clean[i])) {
      mapping$status[i] <- "missing_input"
      mapping$selection_reason[i] <- "Input is missing or blank."
      next
    }
    query_key <- paste0("input:", clean[i])
    hits <- get0(query_key, envir = cached, inherits = FALSE)
    if (is.null(hits)) {
      hit_rows <- unlist(lapply(query_types, function(type) {
        key <- paste(type, normalize(clean[i], type), sep = "\r")
        get0(key, envir = lookup, inherits = FALSE, ifnotfound = integer())
      }), use.names = FALSE)
      hits <- evidence[unique(hit_rows), , drop = FALSE]
      assign(query_key, hits, envir = cached)
    }
    if (!nrow(hits)) next
    preferred <- hits$priority == min(hits$priority)
    preferred_genes <- unique(hits$candidate_gene_id[preferred])
    all_genes <- unique(hits$candidate_gene_id)
    mapping$candidate_count[i] <- length(all_genes)
    mapping$preferred_candidate_count[i] <- length(preferred_genes)
    if (policy == "strict") {
      selected <- preferred & length(preferred_genes) == 1L
      chosen <- if (length(preferred_genes) == 1L) preferred_genes else character()
      reason <- if (length(chosen)) {
        if (min(hits$priority) == 1L) "Unique exact identifier match." else "Unique alias match."
      } else {
        "Multiple preferred genes; no automatic selection."
      }
    } else {
      selected <- rep(TRUE, nrow(hits))
      chosen <- if (length(all_genes) == 1L) all_genes else character()
      reason <- if (length(chosen)) "All evidence points to one gene." else
        "All candidates retained; no unique gene assignment."
    }
    if (length(chosen)) {
      mapping$gene_id[i] <- chosen
      mapping$status[i] <- "matched"
    } else {
      mapping$status[i] <- "ambiguous"
    }
    mapping$selection_reason[i] <- reason
    candidate_blocks[[i]] <- cbind(
      data.frame(input_row_id = rep(i, nrow(hits)),
                 input_id = rep(original[i], nrow(hits)), stringsAsFactors = FALSE),
      hits, preferred = preferred, selected = selected
    )
  }
  nonempty <- !vapply(candidate_blocks, is.null, logical(1))
  if (any(nonempty)) {
    candidates <- do.call(rbind, candidate_blocks[nonempty])
    rownames(candidates) <- NULL
  }
  resolved <- which(mapping$status == "matched")
  if (length(resolved)) {
    pairs <- unique(data.frame(gene_id = mapping$gene_id[resolved],
                               input = clean[resolved], stringsAsFactors = FALSE))
    counts <- table(pairs$gene_id)
    collision_targets <- names(counts)[counts > 1L]
    mapping$target_collision[resolved] <- mapping$gene_id[resolved] %in% collision_targets
  }
  statuses <- c("matched", "ambiguous", "unmatched", "missing_input")
  summary <- data.frame(status = statuses,
                        n_input = as.integer(table(factor(mapping$status, levels = statuses))),
                        stringsAsFactors = FALSE)
  metadata <- list(source = source, release = release, organism = organism,
                   genome_build = genome_build, input_type = input_type,
                   policy = policy, ignore_case = ignore_case,
                   reference_rows = nrow(reference),
                   reference_genes = length(unique(gene_ids)),
                   genekitr_version = tryCatch(
                     as.character(utils::packageVersion("genekitr")),
                     error = function(e) NA_character_),
                   r_version = R.version.string,
                   normalization = "Trim whitespace; normalize identifier case; strip Ensembl gene version suffixes.")
  list(mapping = mapping, candidates = candidates, summary = summary, metadata = metadata)
}
