args <- commandArgs(trailingOnly=TRUE)
out <- args[1]; root <- args[2]
mouse <- length(args) >= 3L && args[3] == "mmusculus"
reference_name <- if (mouse) "MGI" else "HGNC"
reference_scope <- if (mouse) {
  "Mouse Gene records with usable Entrez cross-references and GRCm39 model annotations."
} else {
  "HGNC-approved human records with usable Entrez cross-references."
}
source(file.path(root,"R","scoreIdMappings.R"))
read_tsv <- function(path) utils::read.delim(path,colClasses="character",check.names=FALSE)
queries <- read_tsv(file.path(out,"queries.tsv"))
truth <- read_tsv(file.path(out,"truth.tsv"))
pfiles <- list.files(out,pattern="-predictions.tsv$",full.names=TRUE)
rfiles <- list.files(out,pattern="-runs.tsv$",full.names=TRUE)
predictions <- do.call(rbind,lapply(pfiles,read_tsv))
runs <- do.call(rbind,lapply(rfiles,read_tsv))
scored <- scoreIdMappings(queries,truth,predictions,runs)
write_tsv <- function(x,name) utils::write.table(x,file.path(out,name),
                     sep="\t",quote=TRUE,row.names=FALSE,na="")
write_tsv(scored$metrics,"metrics.tsv")
write_tsv(scored$per_query,"per-query.tsv")
# A review worksheet joins raw targets to the reference. Differences remain
# pending source-level adjudication instead of being labelled biological errors.
review <- queries
gold_sets <- split(truth$target_id, factor(truth$query_id, levels=queries$query_id))
review$reference_targets <- vapply(gold_sets, function(v) paste(sort(unique(v)), collapse=";"), character(1))
discordant <- rep(FALSE,nrow(queries))
for (tool in unique(runs$tool)) {
  pp <- predictions[predictions$tool==tool,,drop=FALSE]
  sets <- split(pp$target_id,factor(pp$query_id,levels=queries$query_id))
  vals <- vapply(sets,function(v) paste(sort(unique(v)),collapse=";"),character(1))
  rr <- runs[runs$tool==tool,,drop=FALSE]
  status <- rr$status[match(queries$query_id,rr$query_id)]
  review[[paste0(tool,"_targets")]] <- unname(vals)
  review[[paste0(tool,"_status")]] <- status
  discordant <- discordant | vals != review$reference_targets | status != "ok"
}
review$review_status <- "pending_source_adjudication"
write_tsv(review[discordant,,drop=FALSE],"discordance-review.tsv")
tools <- unique(runs$tool)
lead <- if ("genekitr_v2_exact_symbol" %in% tools) "genekitr_v2_exact_symbol" else
  "genekitr_audit_strict"
comparisons <- do.call(rbind,lapply(setdiff(tools, lead),function(t) {
  compareIdMappings(scored,lead,t,n_boot=2000,seed=20261130)
}))
write_tsv(comparisons,"paired-yield-differences.tsv")
m <- scored$metrics[scored$metrics$stratum=="ALL",]
pct <- function(x) ifelse(is.na(x),"NA",sprintf("%.1f%%",100*x))
lines <- c(paste("#", reference_name, "reference-defined mapping pilot"),
           "",
           "This is an exploratory pipeline run, not a validated superiority claim.",
           "The frozen reference, tool data ages, profiles and error handling are described in manifest.json and the benchmark protocol.",
           "",
           "## Unique-target tasks",
           "",
           "| Profile | Queries | Completed | Return coverage | Correct yield | Selective accuracy |",
           "| --- | ---: | ---: | ---: | ---: | ---: |")
for (i in which(m$task=="unique")) {
  lines <- c(lines,sprintf("| %s | %d | %s | %s | %s | %s |",
    m$tool[i],m$n_queries[i],pct(m$completion_rate[i]),pct(m$return_coverage[i]),
    pct(m$correct_yield[i]),pct(m$selective_accuracy[i])))
}
lines <- c(lines,"","## Ambiguous reference associations","",
           "| Profile | Completed | Candidate precision | Candidate recall | Exact-set yield | Forced uniqueness |",
           "| --- | ---: | ---: | ---: | ---: | ---: |")
for (i in which(m$task=="ambiguous")) {
  lines <- c(lines,sprintf("| %s | %s | %s | %s | %s | %s |",
    m$tool[i],pct(m$completion_rate[i]),pct(m$candidate_precision[i]),
    pct(m$candidate_recall[i]),pct(m$exact_set_yield[i]),pct(m$forced_unique_rate[i])))
}
lines <- c(lines,"","## Easy artificial negatives","",
           "| Profile | Completed | False acceptance among completed | Correct rejection yield |",
           "| --- | ---: | ---: | ---: |")
for (i in which(m$task=="negative")) {
  lines <- c(lines,sprintf("| %s | %s | %s | %s |",
    m$tool[i],pct(m$completion_rate[i]),pct(m$false_acceptance_rate[i]),
    pct(m$correct_rejection_yield[i])))
}
lines <- c(lines,"","## Interpretation limits","",
           paste("-", reference_scope, "The pilot excludes damaged inputs and protein IDs."),
           "- Data releases differ across tools; historical aliases may legitimately differ. Disagreements need source-level adjudication.",
           "- Audit strict output is a unique-assignment policy, not an all-candidate retrieval policy; its selected outputs will abstain on ambiguity.",
           "- The current-all profile retrieves candidates and is not expected to optimize unique-assignment metrics.",
           "- Error and unsupported statuses stay visible. They never count as correct negative rejection.",
           "- Artificial negatives are an easy sanity check, not real-world specificity evidence.",
           paste("- Shared-alias truth is the", reference_name, "candidate association set."),
           "- Candidate precision/recall use completed calls only; consult completion counts.",
           "- Cluster bootstrap intervals apply to this selected corpus, not all future inputs; they are pointwise exploratory intervals, without multiplicity adjustment.",
           "- The unique-task aggregate equally weights four selected strata, not an observed user-input distribution.",
           "- Discordances are joined to raw outputs in discordance-review.tsv for source-level adjudication.",
           "- Timing is descriptive; cache warmth, network and batching are not standardized.",
           "- No ROC-AUC or PR-AUC is reported without comparable validated confidence scores.")
writeLines(lines,file.path(out,"REPORT.md"),useBytes=TRUE)
