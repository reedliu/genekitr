# Match only single-residue UniProt natural variants on the canonical sequence.
structureVariants <- function(x, variants = NULL) {
  if (!is.null(variants) && (!is.character(variants) || !length(variants) ||
      anyNA(variants) || any(!nzchar(trimws(variants))))) stop("Supply rsIDs or substitutions such as A319V.")
  tab <- data.frame(rsid=character(), change=character(), position=integer(),
                    feature=character(), status=character())
  for (f in x$features) {
    if (!identical(f$type, "Natural variant")) next
    refs <- Filter(function(z) identical(z$database, "dbSNP"), f$featureCrossReferences)
    ids <- vapply(refs, function(z) z$id, "")
    if (!length(ids)) ids <- NA_character_
    alt <- unlist(f$alternativeSequence$alternativeSequences)
    ref <- f$alternativeSequence$originalSequence
    pos <- f$location$start$value
    exact <- isTRUE(f$location$start$modifier == "EXACT") &&
      isTRUE(f$location$end$modifier == "EXACT") &&
      isTRUE(pos == f$location$end$value) && isTRUE(pos >= 1 && pos <= nchar(x$sequence)) &&
      !length(f$location$sequence) && length(ref)==1L && isTRUE(nchar(ref)==1L)
    if (!length(alt)) alt <- NA_character_
    for (a in alt) {
      valid <- exact && !is.na(a) && grepl("^[ACDEFGHIKLMNPQRSTVWYU]$",a)
      status <- if (!valid) "unsupported" else if (!identical(substr(x$sequence,pos,pos),ref))
        "reference_mismatch" else "mapped"
      tab <- rbind(tab,data.frame(rsid=ids,change=if (valid) paste0(ref,pos,a) else NA_character_,
        position=if (valid) pos else NA_integer_,feature=if(length(f$featureId)) f$featureId else NA_character_,
        status=status))
    }
  }
  tab$input <- tab$rsid
  if (!is.null(variants)) {
    tab <- do.call(rbind,lapply(variants,function(q) {
      hit <- which(tolower(tab$rsid)==tolower(trimws(q)) |
                   tab$change==toupper(sub("^p[.]","",trimws(q))))
      z <- tab[if (length(hit)) hit else NA_integer_,,drop=FALSE]
      z$input <- q
      if (!length(hit)) z$status <- "not_in_uniprot"
      z
    }))
    rownames(tab) <- NULL
    if (any(tab$status!="mapped")) warning("Unmapped variants retained in $variants. Check status.",call.=FALSE)
  }
  idx <- match(tab$position,x$confidence$position)
  idx[tab$status!="mapped"] <- NA_integer_
  tab$plddt <- x$confidence$plddt[idx]
  tab$pdb_range <- vapply(seq_len(nrow(tab)),function(i){
    p <- x$structure
    hits <- which(tab$status[i]=="mapped" & p$start<=tab$position[i] & p$end>=tab$position[i])
    if (length(hits)) paste(unique(p$id[hits]),collapse=",") else NA_character_
  },"")
  tab
}
