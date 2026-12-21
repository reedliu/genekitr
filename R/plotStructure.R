#' Plot canonical protein annotations and AlphaFold confidence
#'
#' @param x Result of genStructure().
#' @param type Integrated sequence tracks, domain tracks, confidence or a
#' rotating 3D alpha-carbon trace (optional plotly package).
#' @param base_size Font size in points.
#' @param colours Four colours for increasing pLDDT confidence.
#' @return Editable ggplot, patchwork or plotly widget. Protein annotations use
#' one-based UniProt coordinates. Missing coordinate data are never interpolated.
#' @details The integrated and 3D views mark mapped UniProt substitutions.
#' The 3D trace uses the predicted reference structure. The plotted points
#' do not predict the structure of a mutant protein.
#' @seealso \code{\link{genStructure}()}, \code{\link{genVariant}()}
#' @examples
#' \donttest{
#' x <- genStructure("Q3KQV9", variants = c("rs7037849", "P373S"))
#' p <- plotStructure(x)
#' ggplot2::ggsave(tempfile(fileext = ".pdf"), p, width = 9, height = 6)
#' }
#' @export
plotStructure <- function(x, type=c("integrated","domain","confidence","3D"), base_size=11,
                          colours=c("#E76924","#E7B921","#43ACCF","#1556A3")) {
  type <- match.arg(type)
  if (!is.list(x) || is.null(x$protein$length)) stop("Supply a genStructure() result.")
  if (length(colours)!=4L) stop("Supply four pLDDT colours.")
  v <- x$variants
  if (is.null(v)) v <- structureVariants(x)
  v <- unique(v[v$status=="mapped",c("position","change","rsid")])
  v$label <- ifelse(is.na(v$rsid),v$change,paste(v$rsid,v$change))
  ca <- x$confidence
  if (!nrow(ca) && type %in% c("confidence","3D"))
    stop("No compatible AlphaFold coordinates. Check models and sources.")
  title <- paste(x$protein$gene, x$protein$accession, paste(x$protein$length,"aa"), sep="   /   ")
  if (type=="3D") {
    if (!requireNamespace("plotly", quietly=TRUE)) stop("Install plotly for interactive 3D.")
    ax <- list(visible=FALSE)
    w <- plotly::plot_ly(x=ca$x,y=ca$y,z=ca$z,type="scatter3d",mode="lines+markers",
      text=sprintf("Residue %d   pLDDT %.2f",ca$position,ca$plddt),hoverinfo="text",
      marker=list(size=2.5,color=ca$plddt,colorscale=list(list(0,colours[1]),list(.5,colours[1]),
        list(.50001,colours[2]),list(.7,colours[2]),list(.70001,colours[3]),list(.9,colours[3]),
        list(.90001,colours[4]),list(1,colours[4])),cmin=0,cmax=100,showscale=TRUE,
        colorbar=list(title="pLDDT")),line=list(width=3,color="#667B91"))
    if (nrow(v)) {
      points <- ca[match(v$position,ca$position),]
      w <- plotly::add_trace(w, inherit=FALSE, type="scatter3d", mode="markers",
        x=points$x,y=points$y,z=points$z, marker=list(size=7,color="#BA2957"),
        text=sprintf("%s   pLDDT %.2f",v$label,points$plddt),hoverinfo="text",name="UniProt variant")
    }
    return(plotly::layout(w,title=paste(title,"AlphaFold prediction"),
      scene=list(aspectmode="data",xaxis=ax,yaxis=ax,zaxis=ax)))
  }
  n <- x$protein$length
  style <- list(ggplot2::theme_minimal(base_size=base_size),
    ggplot2::theme(panel.grid.minor=ggplot2::element_blank(),
      panel.grid.major.y=ggplot2::element_blank(),panel.grid.major.x=ggplot2::element_line(colour="#E4EBF0"),
      plot.title=ggplot2::element_text(face="bold",colour="#163353"),
      axis.text=ggplot2::element_text(colour="#213850"),plot.caption=ggplot2::element_text(hjust=0)),
    ggplot2::scale_x_continuous("UniProt residue",limits=c(.5,n+.5),expand=c(0,0)))
  d <- x$domain
  p <- x$structure[!is.na(x$structure$start),]
  tracks <- data.frame()
  if (nrow(d)) tracks <- data.frame(label=paste(d$id,d$name,sep="  "),start=d$start,end=d$end,kind="InterPro")
  if (nrow(p)) tracks <- rbind(tracks,data.frame(label=paste("PDB",p$id,p$chain,p$resolution),
    start=p$start,end=p$end,kind="PDB"))
  s <- x$sites[x$sites$type!="Natural variant",]
  if (nrow(v) && type=="integrated")
    tracks <- rbind(tracks,data.frame(label=if(nrow(v)<=8) v$label else "Natural variants",
      start=v$position,end=v$position,kind="Variant"))
  if (nrow(s) && type=="integrated")
    tracks <- rbind(tracks,data.frame(label=s$type,start=s$start,end=s$end,kind="UniProt"))
  if (nrow(tracks)) {
    tracks$label <- factor(tracks$label,levels=rev(unique(tracks$label)))
    a <- ggplot2::ggplot(tracks,ggplot2::aes(y=.data$label,colour=.data$kind)) +
      ggplot2::geom_segment(ggplot2::aes(x=.data$start-.5,xend=.data$end+.5,yend=.data$label),
        linewidth=3.1,lineend="butt") +
      ggplot2::geom_point(data=tracks[tracks$start==tracks$end,],ggplot2::aes(x=.data$start),size=2.5) +
      ggplot2::scale_colour_manual(values=c(InterPro="#128678",PDB="#B05E15",UniProt="#8660A9",Variant="#BA2957"),name=NULL) +
      style + ggplot2::theme(legend.position="bottom") +
      ggplot2::labs(caption=if(nrow(p)) "PDB ranges indicate sequence mapping. Individual residues may be unresolved.",y=NULL)
  } else a <- ggplot2::ggplot()+style+ggplot2::labs(subtitle="No mapped annotations available")
  if (type=="domain") return(a+ggplot2::ggtitle(title))
  if (!nrow(ca)) return(a+ggplot2::labs(title=title,subtitle="No matching AlphaFold coordinates available"))
  ca$band <- cut(ca$plddt,c(-1,50,70,90,100))
  b <- ggplot2::ggplot(ca) + style +
    ggplot2::geom_hline(yintercept=c(50,70,90),linewidth=.3,linetype=2,colour="#9DAEB9") +
    ggplot2::geom_segment(ggplot2::aes(x=.data$position-.5,xend=.data$position+.5,
      y=.data$plddt,yend=.data$plddt,colour=.data$band),linewidth=1.2,lineend="round") +
    ggplot2::scale_colour_manual(values=colours,drop=FALSE,guide="none") +
    ggplot2::scale_y_continuous(NULL,limits=c(0,100),breaks=c(0,25,50,70,90,100)) +
    ggplot2::labs(title=title,subtitle=sprintf("AlphaFold prediction    /    mean residue pLDDT %.2f",mean(ca$plddt)))
  if (type=="confidence") return(b)
  b <- b+ggplot2::theme(axis.title.x=ggplot2::element_blank(),axis.text.x=ggplot2::element_blank())
  patchwork::wrap_plots(b,a,ncol=1,heights=c(1,max(1,length(unique(tracks$label))/5)))
}
