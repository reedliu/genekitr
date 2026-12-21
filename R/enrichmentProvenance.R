enrichmentProvenance <- function(result, method, geneset, id_type, input, parameters,
                                 background = NULL) {
  annotation <- attr(geneset, "annotation", exact = TRUE)
  declared_id <- if (is.list(annotation)) annotation$id_type
  if (!is.null(declared_id)) id_type <- declared_id
  checksum <- function(x) digest::digest(x, algo = "sha256")
  engine <- if (identical(method, "GSEA")) "fgsea" else "stats"
  software <- c(genekitr = as.character(utils::packageVersion("genekitr")),
                qvalue = as.character(utils::packageVersion("qvalue")))
  software[engine] <- as.character(utils::packageVersion(engine))
  attr(result, "annotation") <- annotation
  attr(result, "enrichment_provenance") <- list(
    method = method,
    organism = geneset$organism,
    collection = geneset$type,
    id_type = id_type,
    annotation = annotation,
    geneset_sha256 = checksum(list(geneset$geneset, geneset$geneset_name)),
    input_sha256 = checksum(input),
    parameters = parameters,
    background = background,
    engine = engine,
    software = software
  )
  result
}
