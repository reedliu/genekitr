#' @export
summary.genekitr_link <- function(object, ...) {
  key <- c("query", "element", "chr", "start", "end")
  top <- function(rows, annotation) {
    entry <- rows[rows$priority == 1L, , drop = FALSE]
    out <- dplyr::summarise(entry,
      first = paste(sort(unique(.data$gene)), collapse = ", "),
      shared = if (all(is.na(.data$shared_contact))) NA else any(.data$shared_contact, na.rm = TRUE),
      basis = if (any(.data$contact %in% "Recorded")) "Contact" else "Distance",
      .by = dplyr::all_of(key))
    names(out)[match(c("first", "shared", "basis"), names(out))] <-
      paste0(annotation, c("_first", "_shared_contact", "_basis"))
    out
  }
  rows <- as.data.frame(object)
  result <- top(rows, "refseq")
  alternate <- attr(object, "gencode")
  if (is.null(alternate)) alternate <- rows[0L, ]
  alternate <- dplyr::semi_join(alternate, result[key], by = key)
  aligned_top <- top(alternate, "gencode")
  matches <- attr(attr(object, "gencode"), "model_matches")
  if (NROW(matches)) {
    names(matches)[names(matches) == "refseq_gene"] <- "gene"
    aligned <- dplyr::left_join(alternate, unique(matches[c("query", "gene", "gencode_gene")]),
                               by = c("query", "gene"))
    alternate$gene <- dplyr::coalesce(aligned$gencode_gene, alternate$gene)
  }
  result <- dplyr::left_join(result, top(alternate, "gencode"), by = key)
  names(aligned_top)[names(aligned_top) == "gencode_first"] <- "gencode_first_aligned"
  result <- dplyr::left_join(result, aligned_top[c(key, "gencode_first_aligned")], by = key)
  result$basis_changed <- result$refseq_basis != result$gencode_basis
  result$tss_sensitive <- rep(NA, nrow(result))
  if ("tss_sensitive" %in% names(rows)) {
    result$tss_sensitive <- dplyr::left_join(result[key], unique(rows[c(key, "tss_sensitive")]),
                                               by = key)$tss_sensitive
  }
  result$annotation_status <- ifelse(!is.na(result$gencode_first), "Compared",
    if (nrow(rows) && all(rows$annotation_status %in% "Skipped")) "Skipped" else "Unavailable")
  attr(result, "provenance") <- attr(object, "provenance")
  result
}

#' @export
print.genekitr_link <- function(x, ..., row.names = FALSE, na.print = "") {
  elements <- summary(x)
  cat("Regulatory elements |", nrow(elements), "\n")
  if (any(elements$annotation_status == "Compared")) {
    cat(sum(elements$tss_sensitive %in% TRUE), "with different first candidates |",
        sum(elements$basis_changed %in% TRUE), "with a different ranking basis\n")
  }
  fields <- c("element", "refseq_first", "gencode_first", "annotation_status")
  refseq <- elements$refseq_shared_contact %in% TRUE
  gencode <- elements$gencode_shared_contact %in% TRUE
  preview <- elements[fields]
  preview$gencode_first <- elements$gencode_first_aligned
  preview$shared_contact <- dplyr::case_when(
    refseq & gencode ~ "Both", refseq ~ "RefSeq", gencode ~ "GENCODE",
    is.na(elements$refseq_shared_contact) & is.na(elements$gencode_shared_contact) ~ NA_character_,
    TRUE ~ "No")
  print(utils::head(preview), row.names = row.names, na.print = na.print, ...)
  cat("Use summary(x) for all elements and as.data.frame(x) for candidate details.\n")
  invisible(x)
}
