#' Compare expression across paired GEO cancer cohorts
#'
#' @param gene Human symbols or Entrez IDs. Omit to list the offline panel.
#' @param tissue One of stomach, pancreas, breast, liver, lung or kidney. A discovery study
#'   sets the tissue automatically.
#' @param discovery Optional GSE accession in the panel. Kept as the reference.
#' @param exclude Additional GSE or GSM accessions to remove entire cohorts.
#' @return A data frame with a row for every input and cohort. The samples
#'   and excluded studies are stored in attributes named samples and excluded.
#' @details The 2026-12-12 panel uses paired human tumor minus non-tumor
#'   microarray contrasts from GEO. The highest mean probe per Entrez ID
#'   was fitted with a patient effect and limma eBayes. BH adjustment covers
#'   all tested genes per study. Same-direction support requires both adjusted
#'   P values below 0.05. Different accessions cannot prove patient independence.
#'   Listing cohorts works offline. The first gene query downloads and verifies
#'   a fixed 7.8 MB reference, then saves it in the Genekitr cache for offline reuse.
#' @examples
#' genCohort(tissue = "stomach")
#' \dontrun{
#' x <- genCohort("INHBA", discovery = "GSE19826")
#' plotCohort(x)
#' }
#' @export
genCohort <- function(gene = NULL, tissue = NULL, discovery = NULL, exclude = NULL) {
  db <- readRDS(system.file("extdata", "paired-geo-catalog.rds", package = "genekitr"))
  m <- db$meta
  m$url <- paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=",m$study)
  m$release <- "2026-12-12"
  m$contrast <- "paired tumor minus non-tumor"
  m$transform <- ifelse(m$log,"log2(x+1)","as deposited")
  m <- m[c("study","tissue","normal","gpl","genes","pm","url","release","contrast","transform")]
  m$transform[m$study=="GSE27262"] <- "log2(x)"
  names(m)[c(3,6)] <- c("pairs","pmid")
  if (!is.null(discovery)) {
    discovery <- toupper(trimws(discovery))
    if (length(discovery)!=1L || !discovery %in% m$study)
      stop("Select one discovery GSE from genCohort().")
    organ <- m$tissue[match(discovery,m$study)]
    if (is.null(tissue)) tissue <- organ
    if (!identical(tolower(tissue),organ)) stop("Discovery tissue does not match.")
  }
  use <- seq_len(nrow(m))
  if (!is.null(tissue)) {
    tissue <- tolower(trimws(tissue))
    if (length(tissue)!=1L || !tissue %in% m$tissue)
      stop("Choose stomach, pancreas, breast, liver, lung or kidney.")
    use <- which(m$tissue==tissue)
  }
  ref <- match(discovery,m$study)
  exclude <- toupper(trimws(exclude))
  if (!all(exclude %in% c(m$study,unlist(lapply(db$samples, function(s) s$gsm)))))
    stop("Unknown exclusion. Use a panel GSE or GSM.")
  drop <- use[vapply(use,function(i)
    m$study[i] %in% exclude || any(db$samples[[i]]$gsm %in% exclude),logical(1))]
  use <- setdiff(use,drop)
  if (!length(use) || any(ref %in% drop)) stop("Cannot exclude the discovery study or all cohorts.")
  use <- unique(c(ref,use))
  samples <- stats::setNames(db$samples[use],m$study[use])
  result <- m[use,,drop=FALSE]
  if (!is.null(gene)) {
    if (!length(gene) || anyNA(gene) || any(!nzchar(trimws(gene)))) stop("Supply nonempty gene IDs.")
    db$stats <- readRDS(releaseReference("paired-geo.rds"))$stats
    key <- toupper(trimws(as.character(gene)))
    # Resolve a symbol once across all selected platforms before looking up rows.
    lookup <- unique(do.call(rbind,lapply(db$stats[use],function(a) {
      j <- which(toupper(a$symbol) %in% key)
      data.frame(symbol=toupper(a$symbol[j]),id=a$id[j])
    })))
    ambiguous <- key %in% lookup$symbol[duplicated(lookup$symbol)]
    ids <- ifelse(grepl("^[0-9]+$",key),key,lookup$id[match(key,lookup$symbol)])
    ids[ambiguous] <- NA
    result <- do.call(rbind,lapply(use,function(i) {
      a <- db$stats[[i]]
      j <- match(ids,a$id)
      data.frame(input_id=as.character(gene), input_row=seq_along(key), entrez=ids,
        symbol=a$symbol[j],probe=a$probe[j],logFC=a$logFC[j],se=a$se[j],padj=a$adj.P.Val[j],
        status=ifelse(ambiguous,"ambiguous",ifelse(is.na(j),"not measured","measured")),
        m[rep(i,length(key)),,drop=FALSE],row.names=NULL)
    }))
    rownames(result) <- NULL
    if (length(ref)) {
      a <- result[seq_along(key),]
      j <- result$input_row
      result$comparison <- ifelse(result$study==discovery,"discovery",
        ifelse(is.na(result$padj) | is.na(a$padj[j]),"unavailable",
          ifelse(result$padj>=.05 | a$padj[j]>=.05,"inconclusive",
            ifelse(result$logFC*a$logFC[j]>0,"concordant","opposite"))))
    }
  }
  attr(result,"samples") <- samples
  attr(result,"excluded") <- m$study[drop]
  result
}

#' @rdname genCohort
#' @param x A gene-level result from genCohort.
#' @export
plotCohort <- function(x) {
  if (!is.data.frame(x) || !all(c("input_id","study","pairs","logFC","padj") %in% names(x)))
    stop("Use genCohort with a gene.")
  x$label <- paste0(x$study,"  (",x$pairs," pairs)")
  x$panel <- paste(x$input_row,x$input_id)
  x$evidence <- ifelse(is.na(x$padj),"Unavailable",ifelse(x$padj<.05,"BH < 0.05","BH >= 0.05"))
  x$label <- factor(x$label,levels=rev(unique(x$label)))
  ggplot2::ggplot(x,ggplot2::aes(x=.data$logFC,y=.data$label)) +
    ggplot2::geom_vline(xintercept=0,colour="grey65",linetype=2) +
    ggplot2::geom_point(ggplot2::aes(colour=.data$evidence),size=3,na.rm=TRUE) +
    ggplot2::geom_text(data=x[is.na(x$padj),,drop=FALSE],x=0,label="NA",colour="grey35") +
    ggplot2::facet_wrap(~panel,ncol=1) +
    ggplot2::scale_colour_manual(values=c("BH < 0.05"="#007C83","BH >= 0.05"="#918895")) +
    ggplot2::labs(x="Paired expression difference (tumor minus non-tumor, log2)",y=NULL,colour=NULL) +
    ggplot2::theme_minimal(base_size=11) +
    ggplot2::theme(legend.position="bottom",panel.grid.major.y=ggplot2::element_blank())
}

#' Pool paired expression differences for one gene and tissue
#'
#' @param x One gene and tissue returned by genCohort.
#' @details Excludes discovery and unavailable rows. Assumes independent
#'   studies with comparable log2 measurements. DerSimonian-Laird random
#'   effects with modified Hartung-Knapp confidence interval (variance
#'   multiplier at least one). Study SE is the sample SD of paired
#'   differences divided by the square root of pair count.
#' @return A summary with contributing and omitted studies, pooled effect,
#'   95 percent interval, Cochran Q, I squared in percent and tau squared.
#' @examples
#' \dontrun{
#' metaCohort(genCohort("INHBA", discovery = "GSE19826"))
#' }
#' @export
metaCohort <- function(x) {
  if (!is.data.frame(x) || !all(c("input_id","input_row","tissue","study","entrez",
      "pairs","logFC","se","contrast") %in% names(x)) || anyDuplicated(x$study) ||
      length(unique(x$input_row)) != 1L || length(unique(x$tissue)) != 1L ||
      length(unique(x$contrast)) != 1L || length(unique(stats::na.omit(x$entrez))) > 1L)
    stop("Select one gene and one tissue with unique studies from genCohort().")
  keep <- is.finite(x$se) & x$se > 0 & is.finite(x$logFC)
  if ("comparison" %in% names(x)) keep <- keep & !x$comparison %in% "discovery"
  k <- sum(keep)
  if (k < 2L) stop("Need at least two measurable non-discovery cohorts with positive SE.")
  y <- x$logFC[keep]
  v <- x$se[keep]^2
  w <- 1/v
  q <- sum(w*(y-stats::weighted.mean(y,w))^2)
  df <- k-1L
  tau <- max(0,(q-df)/(sum(w)-sum(w^2)/sum(w)))
  w <- 1/(v+tau)
  mu <- stats::weighted.mean(y,w)
  half <- stats::qt(.975,df)*sqrt(max(1,sum(w*(y-mu)^2)/df)/sum(w))
  data.frame(gene=x$input_id[1],tissue=x$tissue[1],k=k,pairs=sum(x$pairs[keep]),
    estimate=mu,lower=mu-half,upper=mu+half,Q=q,Q_p=stats::pchisq(q,df,lower.tail=FALSE),
    I2=if (q<=df) 0 else 100*(q-df)/q,tau2=tau,
    studies=paste(x$study[keep],collapse="|"),omitted=paste(x$study[!keep],collapse="|"))
}
