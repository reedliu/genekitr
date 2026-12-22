#' Prioritize genes by recurring paired tumor expression
#'
#' @param gene Human gene symbols or Entrez IDs. Repeated inputs are retained.
#' @param tissue One of stomach, pancreas, breast, liver, lung or kidney.
#' @param exclude Optional GSE or GSM accessions. Each excludes the entire study.
#' @param alpha Within-study BH threshold. The comparison is strictly below alpha.
#' @return A list with summary (one row per input), evidence (original
#' study-level statistics and decision flags), samples, excluded and alpha.
#' @details Uses the cached genCohort panel. The first gene query requires internet access. Rank requires at least two
#' significant contrasts in one direction and none in the other. More
#' supporting studies rank first. Equal counts share a rank. Other inputs have
#' missing ranks and explicit review categories. Coverage counts finite
#' contrasts with valid adjusted P values. Unresolved symbols may simply be
#' absent from the panel. Different studies can share patients. This descriptive
#' ordering cannot establish causality or independent replication.
#' @seealso \code{\link{genCohort}()}, \code{\link{metaCohort}()}, \code{\link{plotPriority}()}
#' @examples
#' \dontrun{
#' x <- genPrioritize(c("INHBA", "UAP1L1", "GKN1", "CD274"), "stomach")
#' x$summary
#' plotPriority(x)
#' }
#' @export
genPrioritize <- function(gene, tissue, exclude = NULL, alpha = 0.05) {
  if (missing(tissue) || !is.character(tissue) || length(tissue)!=1L || is.na(tissue))
    stop("Choose stomach, pancreas, breast, liver, lung or kidney.")
  if (missing(gene) || !is.null(dim(gene)) || !length(gene) ||
      !(is.character(gene) || is.numeric(gene)) || anyNA(gene) ||
      (is.numeric(gene) && any(!is.finite(gene) | gene < 1 | gene != floor(gene))))
    stop("Supply human symbols or Entrez IDs.")
  if (!is.numeric(alpha) || length(alpha)!=1L || !is.finite(alpha) || alpha<=0 || alpha>=1)
    stop("Use a single alpha between 0 and 1.")
  d <- genCohort(gene, tissue=tissue, exclude=exclude)
  prioritySummary(d,alpha)
}

prioritySummary <- function(d, alpha) {
  if (anyDuplicated(d[c("input_row","study")])) stop("Repeated input-study pair.")
  d$usable <- d$status=="measured" & is.finite(d$logFC) &
    is.finite(d$padj) & d$padj>=0 & d$padj<=1
  d$support <- d$usable & d$padj<alpha & d$logFC!=0
  split_rows <- split(seq_len(nrow(d)),d$input_row)
  s <- do.call(rbind,lapply(split_rows,function(i) {
    z <- d[i,]
    up <- sum(z$support & z$logFC>0)
    down <- sum(z$support & z$logFC<0)
    n <- sum(z$usable)
    review <- if (any(z$status=="ambiguous")) "Ambiguous ID" else
      if (all(is.na(z$entrez))) "Unresolved ID" else
      if (n<2L) "Insufficient coverage" else
      if (up && down) "Conflicting" else
      if (up>=2L) "Repeated increase" else
      if (down>=2L) "Repeated decrease" else
      if (up+down==1L) "One study" else "No significant contrast"
    data.frame(z[1,c("input_row","input_id","entrez")],available=n,total=nrow(z),
               up=up,down=down,review=review)
  }))
  eligible <- s$review %in% c("Repeated increase","Repeated decrease")
  s$rank <- match(s$up+s$down,sort(unique((s$up+s$down)[eligible]),decreasing=TRUE))
  s$rank[!eligible] <- NA_integer_
  s <- s[order(s$rank,s$input_row,na.last=TRUE),]
  rownames(s) <- NULL
  list(summary=s,evidence=d,samples=attr(d,"samples"),excluded=attr(d,"excluded"),alpha=alpha)
}

#' Display paired tumor contrasts and candidate review categories
#'
#' @param x Output of genPrioritize().
#' @param base_size Font size in points.
#' @return An editable ggplot. Cells give log fold change for tumor minus
#' paired non-tumor tissue. Asterisks mark significant directional contrasts.
#' @seealso \code{\link{genPrioritize}()}
#' @export
plotPriority <- function(x, base_size = 11) {
  if (!is.list(x) || !is.data.frame(x$summary) || !is.data.frame(x$evidence) ||
      !all(c("rank","review","available") %in% names(x$summary))) stop("Use genPrioritize().")
  s <- x$summary
  d <- x$evidence
  d$row <- nrow(s)+1L-match(d$input_row,s$input_row)
  labs <- unique(paste0(d$study,"\n",d$pairs," pairs"))
  d$col <- match(paste0(d$study,"\n",d$pairs," pairs"),labs)
  d$value <- ifelse(d$usable,d$logFC,NA_real_)
  d$label <- ifelse(d$usable,paste0(sprintf("%.2f",d$logFC),ifelse(d$support,"*","")),"NA")
  lim <- max(c(0.01,abs(d$value)),na.rm=TRUE)
  n <- length(labs)
  title <- paste0(tools::toTitleCase(d$tissue[1]),"  /  Paired tumor expression")
  ggplot2::ggplot(d,ggplot2::aes(.data$col,.data$row)) +
    ggplot2::geom_tile(ggplot2::aes(fill=.data$value),width=.97,height=.91) +
    ggplot2::geom_text(ggplot2::aes(label=.data$label),size=base_size*.31,colour="#112D42") +
    ggplot2::annotate("text",x=n+1,y=rev(seq_len(nrow(s))),
      label=paste0(s$available,"/",s$total),size=base_size*.31,colour="#112D42") +
    ggplot2::annotate("text",x=n+1.65,y=rev(seq_len(nrow(s))),
      label=s$review,hjust=0,size=base_size*.31,colour="#112D42") +
    ggplot2::scale_fill_gradient2(low="#5DAAC8",mid="#F8FAFC",high="#F68C64",
      limits=c(-lim,lim),na.value="#DEE2E6",name="logFC") +
    ggplot2::scale_x_continuous(position="top",limits=c(.5,n+4.6),expand=c(0,0),
      breaks=c(seq_len(n),n+1,n+1.65),labels=c(labs,"Usable","Evidence")) +
    ggplot2::scale_y_continuous(breaks=rev(seq_len(nrow(s))),
      labels=paste0(ifelse(is.na(s$rank),"",paste0("#",s$rank,"   ")),s$input_id),expand=c(0,.55)) +
    ggplot2::labs(x=NULL,y=NULL,title=title,
      subtitle=paste0("Tumor minus non-tumor   /   * within-study BH < ",x$alpha),
      caption="NA = unavailable. Only repeated same-direction support receives a rank.") +
    ggplot2::theme_minimal(base_size=base_size) +
    ggplot2::theme(panel.grid=ggplot2::element_blank(),legend.position="bottom",
      axis.text=ggplot2::element_text(colour="#16354D"),axis.text.y=ggplot2::element_text(face="bold"),
      plot.title=ggplot2::element_text(face="bold",colour="#16354D"),plot.caption=ggplot2::element_text(hjust=0))
}
