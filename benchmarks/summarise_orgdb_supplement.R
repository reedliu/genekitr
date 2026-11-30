args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
  stop("Usage: Rscript benchmarks/summarise_orgdb_supplement.R BASE RUN OUTPUT")
}
baseline <- args[1]
run <- args[2]
output <- args[3]
source("R/scoreIdMappings.R")
read_tsv <- function(path) utils::read.delim(path, colClasses = "character",
                                            check.names = FALSE)
read_profile <- function(path, kind) read_tsv(file.path(path, paste0(kind, ".tsv")))
queries <- read_profile(baseline, "queries")
truth <- read_profile(baseline, "truth")
old <- "genekitr_v2_exact_symbol"
new <- "genekitr_v2_orgdb"
old_predictions <- read_profile(baseline, paste0(old, "-predictions"))
new_predictions <- read_profile(run, paste0(new, "-predictions"))
runs <- rbind(read_profile(baseline, paste0(old, "-runs")),
              read_profile(run, paste0(new, "-runs")))
prediction_keys <- function(x) paste(x$query_id, x$target_id, sep = "\t")
stopifnot(all(runs$status == "ok"),
          all(prediction_keys(old_predictions) %in% prediction_keys(new_predictions)),
          !anyDuplicated(new_predictions$query_id))
old_meta <- jsonlite::read_json(file.path(baseline, paste0(old, "-metadata.json")))
new_meta <- jsonlite::read_json(file.path(run, paste0(new, "-metadata.json")))
stopifnot(identical(old_meta$annotation_md5_after, new_meta$annotation_md5_before),
          identical(new_meta$annotation_md5_before, new_meta$annotation_md5_after))

score <- scoreIdMappings(queries, truth, rbind(old_predictions, new_predictions),
                         runs[c("tool", "query_id", "status")])
dir.create(output, recursive = TRUE, showWarnings = FALSE)
write_tsv <- function(x, name) {
  utils::write.table(x, file.path(output, name), sep = "\t", quote = TRUE,
                     row.names = FALSE, na = "")
}
write_tsv(score$metrics, "metrics.tsv")
write_tsv(compareIdMappings(score, new, old), "paired-yield-difference.tsv")
added <- new_predictions[!new_predictions$query_id %in% old_predictions$query_id, ]
added <- merge(queries, added, by = "query_id", sort = FALSE)
added$reference_match <- prediction_keys(added) %in% prediction_keys(truth)
write_tsv(added, "additional-mappings.tsv")
artifacts <- file.path(run, paste0(new, c("-predictions.tsv", "-runs.tsv",
                                          "-audit.tsv", "-metadata.json")))
stopifnot(all(file.copy(artifacts, output, overwrite = TRUE)))
