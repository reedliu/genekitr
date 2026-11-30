args <- commandArgs(trailingOnly = TRUE)
profile <- args[1]; out <- args[2]; root <- args[3]
options(timeout = 30)
q <- utils::read.delim(file.path(out, "queries.tsv"), colClasses = "character",
                       check.names = FALSE, quote = "", comment.char = "")
predictions <- data.frame(tool=character(), query_id=character(), target_id=character())
runs <- data.frame(tool=profile, query_id=q$query_id, status="ok", detail="completed")
meta <- list(profile=profile, species="Homo sapiens", target="NCBI Entrez Gene ID")
if (profile == "genekitr_legacy_unique") {
  library(genekitr)
} else if (profile != "AnnotationDbi") {
  devtools::load_all(root, quiet=TRUE)
}
if (profile == "AnnotationDbi") {
  library(AnnotationDbi)
  db <- org.Hs.eg.db::org.Hs.eg.db
  meta$AnnotationDbi_version <- as.character(utils::packageVersion("AnnotationDbi"))
  meta$OrgDb_version <- as.character(utils::packageVersion("org.Hs.eg.db"))
  meta$OrgDb_metadata <- AnnotationDbi::metadata(db)
} else {
  meta$package_version <- as.character(utils::packageVersion("genekitr"))
  cache <- file.path(tools::R_user_dir("genekitr",which="data"),"info","gene")
  files <- list.files(cache,pattern="^hsapiens_.*\\.fst$",full.names=TRUE)
  meta$annotation_md5_before <- as.list(stats::setNames(unname(tools::md5sum(files)),basename(files)))
}
add <- function(ids, values) {
  good <- !is.na(values) & grepl("^[0-9]+$",as.character(values))
  if (any(good)) predictions <<- rbind(predictions,
    data.frame(tool=profile,query_id=ids[good],target_id=as.character(values[good])))
}
start <- proc.time()[["elapsed"]]
if (profile == "genekitr_audit_strict") {
  # Mapping uses the Genekitr backend, NEVER the HGNC gold table.
  annotation <- fst::read.fst(file.path(cache,"hsapiens_anno.fst"))
  reference <- unique(annotation[c("entrezid","symbol","ensembl","ncbi_alias","ensembl_alias")])
  reference <- reference[!is.na(reference$entrezid) &
                          grepl("^[0-9]+$",reference$entrezid),,drop=FALSE]
  reference$gene_id <- as.character(reference$entrezid)
  reference$entrezid <- NULL
  audit <- auditId(q$input_id, reference, source="Genekitr annotation cache",
                    organism="Homo sapiens")
  meta$reference_rows <- nrow(reference)
  meta$release <- "unknown; backend cache fingerprints recorded"
  add(q$query_id,audit$mapping$gene_id)
  utils::write.table(audit$mapping,file.path(out,paste0(profile,"-audit.tsv")),
                     sep="\t",quote=TRUE,row.names=FALSE,na="")
} else {
  for (stratum in unique(q$stratum)) {
    rows <- which(q$stratum == stratum)
    keys <- q$input_id[rows]
    result <- tryCatch({
      if (profile == "AnnotationDbi") {
        keytype <- if (q$input_type[rows[1]] == "ensembl") "ENSEMBL" else
          if (stratum == "official_symbol") "SYMBOL" else "ALIAS"
        usable <- intersect(keys,AnnotationDbi::keys(db,keytype=keytype))
        if (!length(usable)) data.frame(input_id=character(),entrezid=character()) else {
          x <- AnnotationDbi::select(db,keys=usable,columns="ENTREZID",keytype=keytype)
          data.frame(input_id=x[[keytype]],entrezid=x$ENTREZID)
        }
      } else {
        transId(keys,transTo="entrez",org="human",
                unique=profile != "genekitr_current_all",keepNA=TRUE)
      }
    },error=function(e) e)
    if (inherits(result,"error")) {
      msg <- conditionMessage(result)
      # A documented no-match rejection is not a server outage. Keep this
      # distinction explicit; do not reinterpret arbitrary failures as no-match.
      no_match <- grepl("Wrong organism or input id has no match",msg,fixed=TRUE)
      runs$status[rows] <- if (no_match) "ok" else "error"
      runs$detail[rows] <- if (no_match) "explicit_no_match_rejection" else "mapping_call_error"
    } else if (nrow(result)) {
      for (i in seq_len(nrow(result))) {
        ix <- rows[keys == as.character(result$input_id[i])]
        if (!length(ix)) stop("Mapping response contains an unknown input.")
        add(q$query_id[ix], rep(result$entrezid[i],length(ix)))
      }
    }
  }
}
meta$mapping_elapsed_seconds <- proc.time()[["elapsed"]] - start
if (profile != "AnnotationDbi") {
  files <- list.files(cache,pattern="^hsapiens_.*\\.fst$",full.names=TRUE)
  meta$annotation_md5_after <- as.list(stats::setNames(unname(tools::md5sum(files)),basename(files)))
}
meta$n_error_queries <- sum(runs$status=="error")
utils::write.table(unique(predictions),file.path(out,paste0(profile,"-predictions.tsv")),
                   sep="\t",quote=TRUE,row.names=FALSE,na="")
utils::write.table(runs,file.path(out,paste0(profile,"-runs.tsv")),
                   sep="\t",quote=TRUE,row.names=FALSE,na="")
jsonlite::write_json(meta,file.path(out,paste0(profile,"-metadata.json")),
                     pretty=TRUE,auto_unbox=TRUE,na="null")
