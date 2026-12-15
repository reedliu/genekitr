#' Trace a human SNV from rsID to alleles, transcripts and ClinVar
#'
#' @param rsid One human rsID. Only GRCh38 single nucleotide substitutions
#' on primary chromosomes are supported.
#' @param alt Optional forward-strand alternate base. Omit for all alleles.
#' @param protein Optional primary UniProt accession. Only plot variants
#' confirmed by both rsID and substitution on the displayed isoform.
#' @param phewas Also retrieve the separate rsID-wide genPhewas result.
#' @return A list with alleles, transcripts, clinvar, sources and optional
#' phewas. The clinical table shows aggregate germline classifications only
#' for matching single variants. Inspect status for unmatched records.
#' @details Queries Ensembl VEP and follows its VCV cross-references to NCBI.
#' Coverage depends on both releases. No linked record does not imply benignity.
#' Check transcript and isoform before comparing protein coordinates.
#' PheWAS includes the full rsID regardless of alt and may use another build.
#' Inspect \code{sources$status} for \code{no_links} or \code{incomplete}.
#' In \code{clinvar}, only \code{matched} rows carry germline classifications.
#' Haplotypes are excluded. A classification of uncertain significance
#' remains uncertain even at high model confidence.
#' With \code{protein}, inspect \code{protein$transcript_matches} before
#' plotting. With \code{phewas = TRUE}, inspect \code{attr(x$phewas, "queries")}.
#' @seealso \code{\link{genStructure}()}, \code{\link{plotStructure}()},
#'   \code{\link{genPhewas}()}, \code{\link{genInfo}()}
#' @examples
#' \donttest{
#' x <- genVariant("rs1122444", protein="Q3KQV9")
#' x$alleles
#' x$protein$transcript_matches
#' x$clinvar
#' x$transcripts
#' plotStructure(x$protein)
#' }
#' @export
genVariant <- function(rsid, alt=NULL, phewas=FALSE, protein=NULL) {
  if (!is.character(rsid) || length(rsid)!=1L || is.na(rsid) || !grepl("^rs[1-9][0-9]*$",rsid))
    stop("Supply one rsID such as rs1122444.")
  if (!is.null(alt) && (!is.character(alt) || length(alt)!=1L || !grepl("^[ACGT]$",toupper(alt))))
    stop("Supply one alternate DNA base.")
  if (!isTRUE(phewas) && !isFALSE(phewas)) stop("phewas must be TRUE or FALSE.")
  out <- variantQuery(rsid,alt)
  if (!is.null(protein)) {
    if (length(protein)!=1L || !is.character(protein) || !grepl("^[A-Z0-9]{6,10}$",protein))
      stop("Supply a primary UniProt accession.")
    x <- genStructure(protein)
    if (!identical(x$protein$accession,protein)) stop("Check the UniProt accession.")
    out$protein <- variantProtein(out,x)
    if (!nrow(out$protein$variants)) message("No matching displayed-isoform substitution for ",protein,".")
  }
  if (phewas) out$phewas <- genPhewas(rsid,output="full")
  out
}

variantQuery <- function(rsid,alt=NULL,fetch=structureFetch) {
  url <- paste0("https://rest.ensembl.org/vep/human/id/",rsid,"?uniprot=1;content-type=application/json")
  read <- function(url) jsonlite::fromJSON(fetch(url),simplifyVector=FALSE)
  data <- read(url)
  if (length(data)!=1L) stop("Expected one Ensembl placement.")
  v <- data[[1]]
  chr <- c(as.character(1:22),"X","Y")
  versions <- c(11,12,12,12,10,12,14,11,12,11,10,12,11,9,10,10,11,10,10,11,9,11,11,10)
  i <- match(v$seq_region_name,chr)
  bases <- strsplit(v$allele_string,"/",fixed=TRUE)[[1]]
  if (!identical(v$id,rsid) || !identical(v$assembly_name,"GRCh38") || is.na(i) ||
      !isTRUE(v$strand==1) || !isTRUE(v$start==v$end) || length(bases)<2L ||
      !all(grepl("^[ACGT]$",bases))) stop("Expected one GRCh38 forward-strand SNV.")
  alts <- bases[-1L]
  if (!is.null(alt)) {
    if (!toupper(alt) %in% alts) stop("Available alternate bases: ",paste(alts,collapse=", "))
    alts <- toupper(alt)
  }
  alleles <- data.frame(rsid=rsid,assembly="GRCh38",chromosome=chr[i],position=v$start,
    ref=bases[1],alt=alts,spdi=sprintf("NC_%06d.%d:%d:%s:%s",i,versions[i],v$start-1L,bases[1],alts))
  tx <- data.frame(alt=character(),gene=character(),transcript=character(),isoform=character(),
                   consequence=character(),change=character())
  for (t in v$transcript_consequences) {
    if (!isTRUE(t$variant_allele %in% alts)) next
    change <- NA_character_
    if (length(t$protein_start) && isTRUE(t$protein_start==t$protein_end) &&
        length(t$amino_acids) && grepl("^[A-Z]/[A-Z]$",t$amino_acids))
      change <- paste0(substr(t$amino_acids,1,1),t$protein_start,substr(t$amino_acids,3,3))
    iso <- unlist(t$uniprot_isoform)
    tx <- rbind(tx,data.frame(alt=t$variant_allele,gene=if(length(t$gene_symbol)) t$gene_symbol else NA_character_,
      transcript=t$transcript_id,isoform=if(length(iso)) iso else NA_character_,
      consequence=paste(unlist(t$consequence_terms),collapse=","),change=change))
  }
  linked <- Filter(function(z) identical(z$id,rsid) && isTRUE(z$start==v$start) &&
    identical(z$seq_region_name,v$seq_region_name), v$colocated_variants)
  ids <- unique(grep("^VCV[0-9]+$",unlist(lapply(linked,function(z) z$var_synonyms$ClinVar)),value=TRUE))
  sources <- data.frame(source="Ensembl VEP",url=url,date=Sys.Date(),status="ok")
  cv <- data.frame(vcv=character(),alt=character(),status=character(),classification=character(),
                   review=character(),conditions=character(),evaluated=character(),url=character())
  if (!length(ids)) {
    message("No ClinVar VCV links returned by Ensembl for ",rsid,".")
    sources <- rbind(sources,data.frame(source="ClinVar",url=NA_character_,date=Sys.Date(),status="no_links"))
  }
  for (batch in split(ids,ceiling(seq_along(ids)/50))) {
    nums <- sub("^VCV0*","",batch)
    endpoint <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&retmode=json&id=",paste(nums,collapse=","))
    Sys.sleep(.35)
    records <- tryCatch(read(endpoint)$result,error=function(e) NULL)
    complete <- all(nums %in% names(records))
    if (!complete) warning("ClinVar response incomplete. Inspect status.")
    sources <- rbind(sources,data.frame(source="ClinVar",url=endpoint,date=Sys.Date(),
      status=if(complete) "ok" else "incomplete"))
    for (j in seq_along(batch)) {
      r <- records[[nums[j]]]
      status <- "unavailable"
      a <- NA_character_
      if (identical(r$accession,batch[j])) {
        status <- "excluded_record_type"
        if (identical(r$obj_type,"single nucleotide variant") && length(r$variation_set)==1L) {
          z <- r$variation_set[[1L]]
          a <- alleles$alt[match(z$canonical_spdi,alleles$spdi)][1]
          same <- any(vapply(z$variation_xrefs,function(k)
            identical(k$db_source,"dbSNP") && identical(paste0("rs",k$db_id),rsid),logical(1)))
          status <- if (!is.na(a) && same) "matched" else "unmatched_allele_or_id"
        }
      }
      g <- if (status=="matched") r$germline_classification
      value <- function(s) if(length(s) && nzchar(s)) s else NA_character_
      terms <- unique(unlist(lapply(g$trait_set,function(t) t$trait_name)))
      cv <- rbind(cv,data.frame(vcv=if(length(r$accession_version)) r$accession_version else batch[j],
        alt=a,status=status,classification=value(g$description),review=value(g$review_status),
        conditions=value(paste(terms,collapse=" | ")),evaluated=value(g$last_evaluated),
        url=paste0("https://www.ncbi.nlm.nih.gov/clinvar/variation/",nums[j],"/")))
    }
  }
  list(alleles=alleles,transcripts=tx,clinvar=cv,sources=sources)
}

variantProtein <- function(out,x) {
  tx <- out$transcripts
  v <- x$variants
  canonical <- c(x$protein$accession,x$displayed_isoforms)
  selected <- tx[tx$isoform %in% canonical & !is.na(tx$change),,drop=FALSE]
  x$variants <- v[v$rsid %in% out$alleles$rsid & v$change %in% selected$change &
                    v$status=="mapped",,drop=FALSE]
  x$transcript_matches <- selected[selected$change %in% x$variants$change,,drop=FALSE]
  x
}
