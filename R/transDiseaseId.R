# Offline exact crosswalk. Only build the index on first use.
disMondo <- local({
  tab <- NULL
  function() {
    if (is.null(tab)) tab <<- utils::read.delim(system.file("extdata","mondo.tsv.gz",
      package="genekitr"), colClasses="character", quote="")
    tab
  }
})

#' Convert disease identifiers using MONDO equivalences
#'
#' Offline mapping using explicit equivalentTo annotations from
#' Mondo Disease Ontology, release 2026-12-01, \url{https://mondo.monarchinitiative.org/}.
#' Specify the ICD edition. Bare codes and broader mappings are not inferred.
#' @param id Character vector of prefixed identifiers with a colon or underscore.
#' @param to One of DOID, MONDO, EFO, MESH, ICD10CM or ICD9.
#' @return One row per input with original and normalized IDs, MONDO intermediate,
#'   target, status and release. Unknown, ambiguous or unavailable equivalents
#'   return missing targets.
#' @examples
#' transDiseaseId(c("MONDO_0001056", "ICD10CM:C16", "EFO:0000305"))
#' @export
transDiseaseId <- function(id, to = "DOID") {
  to <- toupper(to)
  if (length(to) != 1L || !to %in% c("DOID","MONDO","EFO","MESH","ICD10CM","ICD9"))
    stop("Specify DOID, MONDO, EFO, MESH, ICD10CM or ICD9.")
  if (!is.character(id)) stop("Use prefixed character IDs, for example MONDO:0001056.")
  tab <- disMondo()
  key <- sub("^([A-Z0-9]+)_", "\\1:", toupper(trimws(id)))
  mid <- tab$mondo[match(key,tab$id)]
  dest <- tab[startsWith(tab$id,paste0(to,":")), ]
  multi <- duplicated(dest$mondo) | duplicated(dest$mondo, fromLast=TRUE)
  target <- dest$id[match(mid,dest$mondo)]
  same <- startsWith(key,paste0(to,":")) & !is.na(mid)
  ambiguous <- !same & mid %in% dest$mondo[multi]
  target[same] <- key[same]
  target[ambiguous] <- NA_character_
  status <- ifelse(is.na(mid),"unknown",ifelse(ambiguous,"ambiguous",
    ifelse(is.na(target),"no_equivalent","mapped")))
  data.frame(input_id=id, normalized=key, mondo=mid, target_id=target, status=status,
             release=rep("MONDO 2026-12-01",length(id)))
}

# Only recognized namespaces bypass text search. Keep exact source IDs even
# when the crosswalk is incomplete. Never expand one-to-many target IDs.
disMatchCode <- function(query, ids) {
  key <- toupper(trimws(query))
  if (!grepl("^(MONDO|EFO|DOID|MESH|ICD10CM|ICD9|HP|ORPHANET)[:_]", key))
    return(NULL)
  norm <- function(x) sub("^([A-Z0-9]+)_", "\\1:", toupper(trimws(x)))
  key <- norm(key)
  values <- norm(ids)
  keep <- values %in% key
  types <- intersect(sub(":.*", "", unique(values)),
                     c("MONDO","DOID","EFO","MESH","ICD10CM","ICD9"))
  for (type in setdiff(types, sub(":.*", "", key))) {
    mapped <- transDiseaseId(key, type)$target_id
    if (!is.na(mapped)) keep <- keep | values %in% mapped
  }
  keep
}
