#' Explore a protein on its canonical UniProt sequence
#'
#' @param id One gene symbol, Entrez ID, Ensembl gene or UniProt accession.
#' @param org Human ("hs") or mouse ("mm"). Checked against UniProt.
#' @param variants Optional rsIDs or one-letter protein changes such as A319V.
#'   Matches only UniProt natural variants. One rsID may have other alleles
#'   or transcript positions. See the variants table for exclusions.
#' @param refresh Set TRUE to repeat the public queries. Complete results are
#' cached locally by accession until refreshed.
#' @return A list with protein metadata, structure (PDB mappings), domain
#' (InterPro fragments including families), models, confidence (one row per
#' alpha carbon), sites, sources and the raw UniProt features. Source status
#' distinguishes retrieval failures from empty annotations.
#' @details Protein accessions are sent to UniProt and EBI. Model coordinates
#' are used only for a full sequence match. Alternative isoforms are listed
#' separately. PDB chain ranges need not contain observed atoms throughout.
#' High pLDDT supports local geometry and cannot establish enzyme activity.
#' Inspect \code{variants$status} for substitutions excluded from plots.
#' \code{pdb_range} lists sequence overlaps. \code{plddt} measures local
#' confidence in the prediction. Neither measures variant pathogenicity.
#' @seealso \code{\link{genVariant}()}, \code{\link{plotStructure}()},
#'   \code{\link{genProt}()}
#' @examples
#' \donttest{
#' x <- genStructure("UAP1L1")
#' x$structure
#' plotStructure(x)
#' }
#' @export
genStructure <- function(id, org = "hs", refresh = FALSE, variants = NULL) {
  if (length(id) != 1L || !is.atomic(id) || is.na(id) || !nzchar(trimws(id)))
    stop("Supply one gene ID or UniProt accession.")
  id <- trimws(as.character(id))
  org <- mapEnsOrg(tolower(org))
  tax <- c(hsapiens = 9606L, mmusculus = 10090L)[org]
  if (length(tax) != 1L || is.na(tax)) stop("Choose human or mouse.")
  ac <- toupper(id)
  pattern <- "^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$"
  if (!grepl(pattern, ac)) {
    if (grepl("-[0-9]+$",ac) && grepl(pattern, sub("-[0-9]+$", "", ac)))
      stop("Use the primary accession to list isoform models.")
    ids <- transId(id, transTo = "uniprot", org = org)
    ac <- unique(stats::na.omit(ids$uniprot))
    if (length(ac) != 1L || !grepl(pattern, ac))
      stop("Supply one canonical UniProt accession. Matches: ",
           if (length(ac)) paste(ac, collapse = ", ") else "none")
  }
  path <- file.path(tools::R_user_dir("genekitr", "cache"), "structure-v2",
                    paste0(tax, "-", ac, ".rds"))
  if (!refresh && file.exists(path)) {
    out <- readRDS(path)
  } else {
    out <- structureQuery(ac, unname(tax))
    if (!any(out$sources$status == "unavailable")) {
      dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
      if (file.access(dirname(path), 2L) == 0L) {
        tmp <- tempfile(tmpdir = dirname(path))
        on.exit(unlink(tmp))
        saveRDS(out, tmp)
        if (!file.rename(tmp, path)) warning("Could not cache the protein record.")
      }
    }
  }
  out$variants <- structureVariants(out, variants)
  out$input <- id
  out
}

structureFetch <- function(url) {
  h <- curl::new_handle(useragent = "genekitr/1.3.0.9069 (R bioinformatics)",
                        connecttimeout = 8, timeout = 35)
  res <- curl::curl_fetch_memory(url, handle = h)
  if (res$status_code == 204L) return("")
  if (res$status_code != 200L) stop("HTTP ", res$status_code)
  rawToChar(res$content)
}

structureQuery <- function(ac, tax, fetch = structureFetch) {
  sources <- list()
  getData <- function(label, url, parser, required = FALSE) {
    status <- "ok"
    value <- tryCatch({
      text <- fetch(url)
      if (!nzchar(text)) {
        if (required) stop("No record")
        status <- "empty"
        NULL
      } else parser(text)
    }, error = function(e) {
      if (required) stop(label, " lookup failed: ", conditionMessage(e))
      status <<- "unavailable"
      warning(label, " unavailable: ", conditionMessage(e), call. = FALSE)
      NULL
    })
    sources[[label]] <<- data.frame(source = label, url = url, date = Sys.Date(), status = status)
    value
  }
  decode <- function(s) jsonlite::fromJSON(s, simplifyVector = FALSE)
  u <- getData("UniProt", paste0("https://rest.uniprot.org/uniprotkb/", ac, ".json"), decode, TRUE)
  if (!identical(u$primaryAccession, ac) || !isTRUE(u$organism$taxonId == tax))
    stop("UniProt accession or species mismatch. Check id and org.")
  seq <- u$sequence$value
  n <- nchar(seq)
  gene <- if (length(u$genes)) u$genes[[1]]$geneName$value
  if (!length(gene)) gene <- ac
  ip <- getData("InterPro", paste0("https://www.ebi.ac.uk/interpro/api/entry/interpro/protein/uniprot/",
                                  ac, "/?page_size=200"), decode)
  if (length(ip[["next"]])) stop("InterPro response is incomplete.")
  domain <- data.frame(id=character(), name=character(), type=character(), start=integer(), end=integer())
  for (r in ip$results) for (p in r$proteins) {
    if (!identical(toupper(p$accession), ac) || !isTRUE(p$protein_length == n) ||
        !isTRUE(p$organism == tax)) stop("InterPro protein mismatch.")
    for (loc in p$entry_protein_locations) for (f in loc$fragments) {
      if (f$start < 1 || f$end > n || f$end < f$start) stop("Invalid InterPro coordinates.")
      domain <- rbind(domain, data.frame(id=r$metadata$accession, name=r$metadata$name,
                                        type=r$metadata$type, start=f$start, end=f$end))
    }
  }
  pdb <- structurePDB(u$uniProtKBCrossReferences, n)
  af <- getData("AlphaFold", paste0("https://alphafold.ebi.ac.uk/api/prediction/", ac), decode)
  models <- data.frame(id=character(), accession=character(), version=integer(), mean_plddt=numeric(),
                       selected=logical())
  confidence <- data.frame(position=integer(), x=numeric(), y=numeric(), z=numeric(), plddt=numeric())
  for (a in af) {
    use <- identical(a$uniprotAccession, ac) && isTRUE(a$taxId == tax) &&
      identical(a$sequence, seq) && !isTRUE(a$isComplex)
    models <- rbind(models, data.frame(id=a$entryId, accession=a$uniprotAccession,
      version=a$latestVersion, mean_plddt=a$globalMetricValue, selected=use))
    if (!use) next
    if (sum(models$selected) > 1L) stop("Multiple full sequence models.")
    if (!grepl("^https://alphafold[.]ebi[.]ac[.]uk/files/AF-[A-Za-z0-9_-]+[.]pdb$", a$pdbUrl))
      stop("Unexpected AlphaFold file location.")
    ca <- getData("AlphaFold coordinates", a$pdbUrl, function(s) structureCA(s, seq))
    if (nrow(confidence) == 0L && !is.null(ca)) confidence <- ca
  }
  if (nrow(models) && !any(models$selected)) warning("No full-length sequence match for ", ac)
  sites <- data.frame(type=character(), start=integer(), end=integer(), description=character())
  for (f in u$features) {
    if (!f$type %in% c("Natural variant","Modified residue","Binding site","Active site","Glycosylation")) next
    if (length(f$location$start$value) && length(f$location$end$value)) {
      desc <- if (length(f$ligand$name)) f$ligand$name else f$description
      sites <- rbind(sites, data.frame(type=f$type, start=f$location$start$value,
        end=f$location$end$value, description=if (length(desc)) desc else ""))
    }
  }
  displayed <- unlist(lapply(u$comments,function(cmt) {
    if (identical(cmt$commentType,"ALTERNATIVE PRODUCTS"))
      lapply(cmt$isoforms,function(z) if (identical(z$isoformSequenceStatus,"Displayed")) z$isoformIds)
  }),use.names=FALSE)
  list(displayed_isoforms=displayed,protein=data.frame(gene=gene, accession=ac, taxid=tax, length=n,
                          version=u$entryAudit$entryVersion), sequence=seq,
       structure=pdb, domain=domain, models=models, confidence=confidence,
       sites=sites, features=u$features, sources=do.call(rbind, sources))
}

structurePDB <- function(refs, n) {
  out <- data.frame(id=character(), chain=character(), start=integer(), end=integer(),
                    method=character(), resolution=character(), url=character())
  for (r in refs) if (identical(r$database,"PDB")) {
    prop <- stats::setNames(vapply(r$properties, function(p) p$value, ""),
                            vapply(r$properties, function(p) p$key, ""))
    ranges <- strsplit(unname(prop["Chains"]), ", *")[[1]]
    for (s in ranges) {
      match <- regmatches(s, regexec("^([^=]+)=([0-9]+)-([0-9]+)$",s))[[1]]
      span <- as.integer(match[3:4])
      if (anyNA(span) || span[1] < 1 || span[2] > n || span[1] > span[2]) span[] <- NA_integer_
      out <- rbind(out, data.frame(id=r$id, chain=match[2], start=span[1], end=span[2],
        method=unname(prop["Method"]), resolution=unname(prop["Resolution"]),
        url=paste0("https://www.rcsb.org/structure/",r$id)))
    }
  }
  out
}

structureCA <- function(text, sequence) {
  lines <- strsplit(text, "\n", fixed=TRUE)[[1L]]
  ca <- lines[startsWith(lines,"ATOM  ") & substr(lines,13,16)==" CA "]
  num <- function(i,j) as.numeric(substr(ca,i,j))
  out <- data.frame(position=num(23,26), x=num(31,38), y=num(39,46), z=num(47,54), plddt=num(61,66))
  aa <- stats::setNames(strsplit("ARNDCQEGHILKMFPSTWYVUOX","")[[1]],
    strsplit("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL SEC PYL UNK"," ")[[1]])
  if (!nrow(out) || !all(is.finite(as.matrix(out))) || any(out$plddt < 0 | out$plddt > 100) ||
      !identical(as.integer(out$position),seq_len(nchar(sequence))) ||
      !identical(paste0(aa[substr(ca,18,20)],collapse=""),sequence))
    stop("AlphaFold residues do not match the reference.")
  out
}
