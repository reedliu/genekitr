args <- commandArgs(trailingOnly = TRUE)
profile <- args[1]; out <- args[2]; root <- args[3]
org <- if (length(args) >= 4L) match.arg(args[4], c("hsapiens", "mmusculus")) else "hsapiens"
db_package <- if (org == "mmusculus") "org.Mm.eg.db" else "org.Hs.eg.db"
species <- if (org == "mmusculus") "Mus musculus" else "Homo sapiens"
options(timeout = 30)
q <- utils::read.delim(file.path(out, "queries.tsv"), colClasses = "character",
                       check.names = FALSE, comment.char = "")
predictions <- data.frame(tool=character(), query_id=character(), target_id=character())
runs <- data.frame(tool=profile, query_id=q$query_id, status="ok", detail="completed")
meta <- list(profile=profile, species=species, target="NCBI Entrez Gene ID")
orgdb_profile <- profile %in% c("AnnotationDbi", "clusterProfiler_bitr")
if (profile == "genekitr_legacy_unique") {
  library(genekitr)
} else if (!orgdb_profile) {
  devtools::load_all(root, quiet=TRUE)
}
if (orgdb_profile) {
  library(AnnotationDbi)
  db <- getExportedValue(db_package, db_package)
  meta$AnnotationDbi_version <- as.character(utils::packageVersion("AnnotationDbi"))
  if (profile == "clusterProfiler_bitr") {
    meta$clusterProfiler_version <- as.character(utils::packageVersion("clusterProfiler"))
  }
  meta$OrgDb_version <- as.character(utils::packageVersion(db_package))
  meta$OrgDb_metadata <- AnnotationDbi::metadata(db)
} else {
  meta$package_version <- as.character(utils::packageVersion("genekitr"))
  cache <- file.path(tools::R_user_dir("genekitr",which="data"),"info","gene")
  files <- list.files(cache,pattern=paste0("^", org, "_.*\\.fst$"),full.names=TRUE)
  meta$annotation_md5_before <- as.list(stats::setNames(unname(tools::md5sum(files)),basename(files)))
}
add <- function(ids, values) {
  good <- !is.na(values) & grepl("^[0-9]+$",as.character(values))
  if (any(good)) predictions <<- rbind(predictions,
    data.frame(tool=profile,query_id=ids[good],target_id=as.character(values[good])))
}
if (!orgdb_profile) {
  convert <- genekitr::transId
  normalize_id <- function(id) {
    ns <- asNamespace("genekitr")
    get("replace_back", ns)(get("replace_greek", ns)(id))
  }
  if (profile == "genekitr_current_unique") {
    # Reuse the pre-change implementation in the same mapping environment.
    baseline <- file.path(root, "benchmarks", "results", "hgnc-pilot-2026-11-30",
                          "implementation", "genInfo.R")
    functions <- new.env(parent=environment(convert))
    sys.source(baseline, envir=functions)
    environment(convert) <- functions
    meta$baseline_file_md5 <- unname(tools::md5sum(baseline))
  }
}
start <- proc.time()[["elapsed"]]
use_orgdb <- profile == "genekitr_v2_orgdb"
fallback_audit <- list()
if (profile %in% c("genekitr_audit_strict", "genekitr_audit_candidates")) {
  # Mapping uses the Genekitr backend, NEVER the HGNC gold table.
  annotation <- fst::read.fst(file.path(cache, paste0(org, "_anno.fst")))
  reference <- unique(annotation[c("entrezid","symbol","ensembl","ncbi_alias","ensembl_alias")])
  reference <- reference[!is.na(reference$entrezid) &
                          grepl("^[0-9]+$",reference$entrezid),,drop=FALSE]
  reference$gene_id <- as.character(reference$entrezid)
  reference$entrezid <- NULL
  audit <- auditId(q$input_id, reference, source="Genekitr annotation cache",
                    organism=species)
  meta$reference_rows <- nrow(reference)
  meta$release <- "unknown; backend cache fingerprints recorded"
  if (profile == "genekitr_audit_candidates") {
    preferred <- audit$candidates[audit$candidates$preferred, , drop=FALSE]
    add(q$query_id[preferred$input_row_id], preferred$candidate_gene_id)
    meta$prediction_policy <- "all preferred candidates, including unresolved ties"
  } else {
    add(q$query_id,audit$mapping$gene_id)
  }
  utils::write.table(audit$mapping,file.path(out,paste0(profile,"-audit.tsv")),
                     sep="\t",quote=TRUE,row.names=FALSE,na="")
} else {
  for (stratum in unique(q$stratum)) {
    rows <- which(q$stratum == stratum)
    keys <- q$input_id[rows]
    result <- tryCatch({
      if (orgdb_profile) {
        keytype <- if (q$input_type[rows[1]] == "ensembl") "ENSEMBL" else
          if (stratum == "official_symbol") "SYMBOL" else "ALIAS"
        usable <- intersect(keys,AnnotationDbi::keys(db,keytype=keytype))
        if (!length(usable)) data.frame(input_id=character(),entrezid=character()) else {
          x <- if (profile == "clusterProfiler_bitr") {
            clusterProfiler::bitr(usable, fromType=keytype, toType="ENTREZID",
                                  OrgDb=db, drop=FALSE)
          } else {
            AnnotationDbi::select(db,keys=usable,columns="ENTREZID",keytype=keytype)
          }
          data.frame(input_id=x[[keytype]],entrezid=x$ENTREZID)
        }
      } else {
        args <- list(id=keys, transTo="entrez", org=org,
                     unique=profile != "genekitr_current_all", keepNA=TRUE)
        if (use_orgdb) args$fallback <- "orgdb"
        do.call(convert, args)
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
      response_ids <- as.character(result$input_id)
      response_keys <- if (orgdb_profile || use_orgdb) keys else normalize_id(keys)
      # Only assign a normalized response when its original input is unique.
      indices <- lapply(response_ids, function(id) {
        if (is.na(id)) return(integer())
        which(response_keys == id)
      })
      if (any(lengths(indices) == 0L)) {
        runs$status[rows] <- "error"
        runs$detail[rows] <- "unexpected_response_identifier"
        next
      }
      collided <- unique(unlist(indices[lengths(indices) > 1L], use.names=FALSE))
      if (length(collided)) {
        runs$status[rows[collided]] <- "error"
        runs$detail[rows[collided]] <- "nonunique_normalized_response_identifier"
      }
      matched <- lengths(indices) == 1L
      add(q$query_id[rows[unlist(indices[matched], use.names=FALSE)]],
          result$entrezid[matched])
      if (use_orgdb) {
        audit <- attr(result, "mapping_audit")
        meta$OrgDb <- if (is.null(audit$orgdb)) meta$OrgDb else audit$orgdb
        audit$status$query_id <- q$query_id[rows[match(audit$status$input_id, keys)]]
        fallback_audit[[stratum]] <- audit$status
      }
    }
  }
}
meta$mapping_elapsed_seconds <- proc.time()[["elapsed"]] - start
if (!orgdb_profile) {
  files <- list.files(cache,pattern=paste0("^", org, "_.*\\.fst$"),full.names=TRUE)
  meta$annotation_md5_after <- as.list(stats::setNames(unname(tools::md5sum(files)),basename(files)))
}
meta$n_error_queries <- sum(runs$status=="error")
if (length(fallback_audit)) {
  utils::write.table(do.call(rbind, fallback_audit),
                     file.path(out, paste0(profile, "-audit.tsv")),
                     sep="\t", quote=TRUE, row.names=FALSE, na="")
}
utils::write.table(unique(predictions),file.path(out,paste0(profile,"-predictions.tsv")),
                   sep="\t",quote=TRUE,row.names=FALSE,na="")
utils::write.table(runs,file.path(out,paste0(profile,"-runs.tsv")),
                   sep="\t",quote=TRUE,row.names=FALSE,na="")
jsonlite::write_json(meta,file.path(out,paste0(profile,"-metadata.json")),
                     pretty=TRUE,auto_unbox=TRUE,na="null")
