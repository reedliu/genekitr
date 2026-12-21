#' Link several readouts in one figure
#'
#' @param x A compareGSEA result, a single-group genORA table, a normalized
#'   gene-by-sample numeric matrix, a genSurv result or a genStructure result.
#' @param term One tested GSEA term ID. Required for a GSEA comparison.
#' @param values For ORA, a numeric matrix with original input IDs in rows.
#'   Cells are displayed as supplied on a zero-centred scale.
#' @param group For PCA, a group per sample. Named groups are matched to columns.
#' @param labels Optional named gene display labels, keyed by original ranked
#'   IDs for GSEA or matrix row IDs for ORA.
#' @param top Maximum genes in the GSEA or ORA matrix. Use up to 25.
#' @param colour Optional vector of group colours. For ORA use two endpoint
#'   colours and for structures use four colours in increasing pLDDT order.
#' @param unit Short legend for supplied ORA values, for example "log2 FC".
#' @return A ggplot. Inspect attr(p, "plot_data") for the source rows,
#'   selected IDs and intermediate statistics.
#' @details Export near 183 mm wide by 110 mm high (125 mm for structures). Use short labels.
#'   GSEA displays at most six groups. Rank percentiles use each group's
#'   own denominator. GSEA reserves half the display for partially shared genes when
#'   available. Within each class order by group count
#'   then gene ID. ORA uses up to six terms ordered by adjusted P and shows
#'   frequently matched IDs, reserving one per term where possible. Ties are resolved by ID. Use one
#'   foreground at a time. Brackets join genes with identical memberships. The links describe membership, not causality.
#'   PCA uses all complete finite input values, centres genes without scaling
#'   and orders samples by complete linkage on one minus Pearson correlation.
#'   Supply normalized log expression, at least three and at most 24 samples.
#'   The first two component scores share the sample order.
#'   The Kaplan-Meier display uses the supplied split and a separate continuous
#'   univariable Cox estimate per SD. The projection of the predicted
#'   backbone shows positions only. Colours do not estimate variant impact.
#' @examples
#' m <- matrix(log2(1:48), 12, dimnames = list(paste0("g",1:12), LETTERS[1:4]))
#' plotPanel(m, group = c("A", "B", "A", "B"))
#' @export
plotPanel <- function(x, term = NULL, values = NULL, group = NULL,
                      labels = NULL, top = 16L, colour = NULL, unit = "Value") {
  checkPlotTop(top)
  if (top > 25) stop("Use top <= 25 for readable gene labels.")
  palette <- function(n, default) {
    if (is.null(colour)) return(rep(default, length.out = n))
    if (length(colour) < n) stop("Supply at least ", n, " colours.")
    unname(colour[seq_len(n)])
  }
  if (inherits(x, "genekitr_gsea_result"))
    return(evidenceGsea(x, term, labels, top, palette))
  if (is.matrix(x)) return(evidencePca(x, group, palette))
  if (inherits(x, "genSurv")) return(evidenceSurv(x, palette))
  if (is.list(x) && is.data.frame(x$protein) && !is.null(x$protein$accession))
    return(evidenceStructure(x, palette))
  if (is.data.frame(x)) return(evidenceOra(x, values, labels, top, palette, unit))
  stop("Supply a compareGSEA, genORA, genSurv or genStructure result or a matrix.")
}

evLabel <- function(ids,labels) {
  if (is.null(labels)) return(ids)
  if (is.null(names(labels)) || anyDuplicated(names(labels)))
    stop("Supply a uniquely named vector of display labels.")
  text <- as.character(labels[ids])
  ifelse(is.na(text) | !nzchar(text),ids,text)
}
evColour <- c("#2166AC","#DA5943","#048A81","#9362A7","#CC8D1B","#46515F")
evReturn <- function(p,...) {
  attr(p,"plot_data") <- list(...)
  p
}
evMap <- function(r, lower, upper) {
  if (!is.finite(diff(r)) || diff(r)<=0) stop("Cannot draw a constant or missing axis.")
  function(x) lower+(x-r[1])/diff(r)*(upper-lower)
}
evTicks <- function(r,n=4) {
  a <- pretty(r,n)
  a[a>=r[1] & a<=r[2]]
}

evidenceGsea <- function(x,term,labels,top,palette) {
  if (length(term)!=1L || !term %in% x$results$term_id)
    stop("Choose one reported term ID.")
  z <- x$results[x$results$term_id==term,]
  n <- nrow(z)
  if (n<2 || n>6 || anyDuplicated(z$group) || any(z$status!="tested") ||
      any(!is.finite(z$NES))) stop("Choose a term tested in two to six groups.")
  cols <- palette(n,evColour)
  sets <- x$inputs$geneset
  if (!is.data.frame(sets)) sets <- sets$geneset
  ranks <- x$inputs$rankings
  if (!is.null(ranks$rankings) && is.list(ranks$rankings)) ranks <- ranks$rankings
  curves <- lapply(z$group,function(g) {
    r <- ranks[[g]]
    if (!is.numeric(r) || !length(r) || is.null(names(r))) stop("Missing saved ranks.")
    u <- calcScore(sets,r,term,1)
    u$group <- g
    u$fraction <- (u$x-1)/(length(r)-1)
    u
  })
  edge <- x$leading_edge[x$leading_edge$term_id==term,]
  genes <- unique(as.character(edge$gene_id))
  mat <- vapply(z$group,function(g) {
    a <- genes %in% edge$gene_id[edge$group==g]
    a[!genes %in% names(ranks[[g]])] <- NA
    a
  },logical(length(genes)))
  mat <- matrix(mat,ncol=n,dimnames=list(genes,z$group))
  count <- rowSums(mat,na.rm=TRUE)
  all <- order(-count,genes)
  # Reserve half the columns for partial membership across groups.
  ix <- utils::head(unique(c(utils::head(all[count[all]==n],ceiling(top/2)),
     all[count[all]<n],all)),top)
  if (!length(ix)) stop("No leading-edge members.")
  shown <- mat[ix,,drop=FALSE]
  span <- range(0,unlist(lapply(curves,function(a)a$runningScore)))
  nm <- evLabel(rownames(shown),labels)
  base <- 32.8+1.55*n
  dy <- min(3.85,18/n)
  last <- base+n*dy
  yy <- base+(seq_len(n)-.5)*dy
  dx <- min(4.8,52/nrow(shown))
  cx <- 46+(seq_along(nm)-.5)*dx
  fx <- evMap(c(0,1),46,98)
  fy <- evMap(span,28,6)
  ticks <- evTicks(span)
  title <- gsub("_"," ",sub("^HALLMARK_","",term))
  p <- panelPage(max(60,last+max(nchar(nm))*.95+1)) +
    panelText(1,4,stringr::str_wrap(title,32),3.05,fontface="bold",hjust=0) +
    panelText(1,10,sprintf("%d of %d leading-edge genes shown",length(ix),length(genes)),2.55,hjust=0) +
    panelText(1,13,sprintf("%d of %d shared by all %d groups",sum(count==n),length(genes),n),2.4,hjust=0) +
    panelBox(1,17,2.6,18.6,"#45556A",NA) +
    panelBox(1,20.3,2.6,21.9,"#E2E6EB",NA) +
    panelText(1.8,24.4,"-",2.7) +
    panelText(4,c(17.8,21.1,24.4),c("Leading edge (group colour)","Ranked outside leading edge","Absent from ranking"),2.45,hjust=0) +
    panelLine(46,6,46,28) + panelLine(46,28,98,28) +
    panelLine(46,fy(ticks),45.5,fy(ticks)) + panelText(45,fy(ticks),round(ticks,3),2.35,hjust=1) +
    panelText(39,17,"Running enrichment score",2.58,angle=90) +
    panelLine(46,fy(0),98,fy(0),"grey50",.16,linetype=2) +
    panelText(72,1.5,"Rank percentile",2.55) +
    panelLine(46,5.6,98,5.6) + panelLine(fx(seq(0,1,.25)),5.6,fx(seq(0,1,.25)),5.1) +
    panelText(fx(seq(0,1,.25)),4,seq(0,100,25),2.33) +
    panelText(1,base-2,"Group",2.44,fontface="bold",hjust=0) +
    panelText(c(23,30,39,72),base-2,c("Ranked","NES","Adj. P","Leading-edge membership"),2.44,fontface="bold") +
    panelLine(1,base-.4,98,base-.4,"grey60")
  for(i in seq_len(n)) {
    a <- curves[[i]]
    peak <- which.max(abs(a$runningScore))
    if (nrow(a)!=z$ranking_size[i] || abs(a$runningScore[peak]-z$ES[i])>1e-4)
      stop("Recalculated score differs from saved ranks or term membership.")
    y <- yy[i]
    hits <- fx(a$fraction[a$position==1])
    p <- p + ggplot2::annotate("path",x=fx(a$fraction),y=-fy(a$runningScore),colour=cols[i],linewidth=.43) +
      ggplot2::annotate("point",x=fx(a$fraction[peak]),y=-fy(a$runningScore[peak]),
                        colour="white",fill=cols[i],shape=21,size=2.35,stroke=.25) +
      panelLine(hits,28.5+(i-1)*1.55,hits,29.7+(i-1)*1.55,cols[i],.23) +
      panelLine(1,y,3.2,y,cols[i],.68) +
      panelText(4,y,sub(" / ","  ",z$group[i],fixed=TRUE),2.33,hjust=0) +
      panelText(23,y,format(z$ranking_size[i],big.mark=","),2.34) +
      panelText(30,y,sprintf("%+.2f",z$NES[i]),2.54,colour=cols[i],fontface="bold") +
      panelText(39,y,formatC(z$p_adjust[i],format="e",digits=2),2.31)
  }
  for(i in seq_len(n)) {
    y <- yy[i]
    p <- p + panelBox(cx-dx*.48,y-dy*.46,cx+dx*.48,y+dy*.46,
            ifelse(is.na(shown[,i]),"white",ifelse(shown[,i],cols[i],"#E2E6EB")),NA)
    if(anyNA(shown[,i])) p <- p + panelText(cx[is.na(shown[,i])],y,"-",2.45)
  }
  p <- p + panelText(cx,last+.7,nm,2.32,angle=90,hjust=1,fontface="italic") +
    panelText(1,last+2,"Dots mark ES peaks. Ticks mark gene-set hits.",2.3,hjust=0)
  evReturn(p,results=z,curves=curves,leading=mat,displayed=shown)
}

evidenceOra <- function(x,values,labels,top,palette,unit) {
  checkPlotMatrix(values)
  if (!all(c("Count","Description","p.adjust","geneID") %in% names(x)) ||
      length(unique(x$Cluster))>1 || !is.numeric(x$p.adjust) || any(x$p.adjust<0 | x$p.adjust>1,na.rm=TRUE))
    stop("Supply one ORA group with Count, Description, p.adjust and geneID.")
  z <- utils::head(x[order(x$p.adjust,x$Description,na.last=NA),,drop=FALSE],6)
  if(!nrow(z) || any(!is.finite(z$Count) | z$Count<=0)) stop("No valid ORA rows.")
  ids <- if ("geneID_input" %in% names(z)) z$geneID_input else z$geneID
  members <- lapply(strsplit(as.character(ids),"/",fixed=TRUE),unique)
  genes <- unique(unlist(members))
  if (!length(genes) || anyNA(genes) || any(!nzchar(genes))) stop("Incomplete ORA membership.")
  mat <- matrix(unlist(lapply(members,function(g)genes%in%g)),nrow=length(genes))
  dimnames(mat) <- list(genes,rownames(z))
  keep <- intersect(genes[order(-rowSums(mat),genes)],rownames(values))
  if (!length(keep)) stop("No ORA input IDs match the matrix.")
  anchors <- unique(unlist(lapply(members,function(g)utils::head(intersect(keep,g),1))))
  sel <- intersect(keep,utils::head(unique(c(anchors,keep)),top))
  m <- values[sel,,drop=FALSE]
  link <- mat[sel,,drop=FALSE]
  if (ncol(m)>10) stop("Choose up to ten matrix columns.")
  if (!any(is.finite(m))) stop("No finite values for the displayed genes.")
  if (!is.character(unit) || length(unit)!=1 || is.na(unit)) stop("Supply a single unit label.")
  n <- nrow(z)
  # Keep the deterministic selection, then bundle identical membership profiles.
  key <- apply(link,1,function(row)paste(which(row),collapse="-"))
  ix <- order(match(key,unique(key)))
  m <- m[ix,,drop=FALSE]
  link <- link[ix,,drop=FALSE]
  k <- nrow(m)
  h <- min(4,46/k)
  y <- 34+(seq_len(k)-.5-k/2)*h
  cy <- 10+(seq_len(n)-.5)*48/n
  dx <- min(3.55,26/ncol(m))
  end <- 83-dx*ncol(m)
  cx <- end+(seq_len(ncol(m))-.5)*dx
  pal <- palette(2,c("#1D639D","#C82F39"))
  ink <- c("#3379AE","#279E92","#8C68AC","#D37546","#B64971","#60798C")
  p <- panelPage(62) +
    panelText(1,3,"Enriched terms",2.78,hjust=0,fontface="bold") +
    panelText(c(27,34),3,c("Adj. P","Hits"),2.57,fontface="bold") +
    panelText(1,6,sprintf("%d shown of %d matched genes (%d total)",k,length(keep),length(genes)),2.36,hjust=0) +
    panelText(cx,min(y)-h/2-.85,colnames(m),2.34,angle=90,hjust=0) +
    panelText(84,min(y)-h/2-1.55,"Gene",2.5,fontface="bold",hjust=0) +
    panelText(1,cy,stringr::str_wrap(z$Description,28),2.52,hjust=0) +
    panelText(27,cy,formatC(z$p.adjust,format="e",digits=2),2.38) +
    panelText(34,cy,z$Count,2.51) +
    panelLine(1,8,38,8,"grey55")
  t <- seq(0,1,length.out=55)
  for (id in unique(key)) {
    rows <- which(key[ix]==id)
    src <- which(link[rows[1],])
    y0 <- mean(y[rows])
    dest <- y0+(seq_along(src)-(length(src)+1)/2)*min(.74,.78*h*length(rows)/length(src))
    for(j in seq_along(src)) {
      i <- src[j]
      p <- p + ggplot2::annotate("path",x=38+(end-41)*t,
            y=-(cy[i]+(dest[j]-cy[i])*t*t*(3-2*t)),colour=ink[i],linewidth=.41,alpha=.81)
    }
    r <- range(y[rows])+c(-.32,.32)*h
    p <- p + panelLine(end-2.3,r[1],end-2.3,r[2],"#485561",.24) +
      panelLine(end-2.3,r,end-.6,r,"#485561",.24) +
      ggplot2::annotate("point",x=end-3,y=-dest,colour=ink[src],size=.88)
  }
  for(i in seq_len(n)) p <- p + ggplot2::annotate("point",x=38,y=-cy[i],
        fill=ink[i],size=5.5*sqrt(z$Count[i]/max(z$Count)),shape=21,stroke=0)
  p <- p + ggplot2::geom_tile(data=data.frame(x=rep(cx,each=k),y=-rep(y,ncol(m)),v=c(m)),
        ggplot2::aes(.data$x,.data$y,fill=.data$v),width=dx,height=h,colour="white",linewidth=.25) +
    panelText(84,y,evLabel(rownames(m),labels),2.46,hjust=0,fontface="italic") +
    panelKey(m,pal,95,26,13,unit)
  if(anyNA(m)) p <- p + panelBox(95,43,97.1,45,"#DAE0E5",NA) + panelText(96,46.7,"NA",2.25)
  evReturn(p,terms=z,membership=mat,displayed=link,values=m,unmatched=setdiff(genes,keep))
}

evidencePca <- function(x,group,palette) {
  checkPlotMatrix(x)
  n <- ncol(x)
  if(n<3 || n>24 || nrow(x)<2 || anyNA(x) || any(apply(x,2,stats::sd)==0))
    stop("Supply 3 to 24 complete, nonconstant samples.")
  if(is.null(group)) group <- rep("All",n)
  if(!is.null(names(group))) {
    if(anyDuplicated(names(group)) || !setequal(names(group),colnames(x)))
      stop("Match group names to sample IDs.")
    group <- group[colnames(x)]
  }
  if(length(group)!=n || anyNA(group) || length(unique(group))>6)
    stop("Use one group per sample and at most six groups.")
  group <- as.character(group)
  names(group) <- colnames(x)
  pal <- stats::setNames(palette(length(unique(group)),evColour),unique(group))
  pc <- stats::prcomp(t(x),center=TRUE,scale.=FALSE)
  frac <- 100*pc$sdev^2/sum(pc$sdev^2)
  if(!is.finite(frac[2]) || frac[2]<1e-10) stop("Two variable components are required.")
  cm <- stats::cor(x)
  tree <- stats::hclust(stats::as.dist(1-cm),method="complete")
  ids <- colnames(x)[tree$order]
  dx <- 41/n
  cx <- 13+(seq_len(n)-.5)*dx
  cy <- 13+(seq_len(n)-.5)*dx
  rng <- c(floor(min(cm)*100)/100,1)
  if(diff(rng)==0) stop("All sample correlations equal one.")
  cmap <- grDevices::colorRampPalette(c("#FEF4D9","#ECA676","#BD3F59","#5B2052"),space="Lab")(101)
  idx <- function(r) pmax(1,pmin(101,round(100*(r-rng[1])/diff(rng))+1))
  gc <- unname(pal[group[ids]])
  p <- panelPage(max(61,56+max(nchar(ids)))) +
    panelBox(rep(cx-dx/2,n),rep(cy-dx/2,each=n),rep(cx+dx/2,n),rep(cy+dx/2,each=n),
             cmap[idx(c(cm[ids,ids]))],"white",.14) +
    panelBox(cx-dx/2,11.1,cx+dx/2,12.55,gc,NA) +
    panelBox(11.1,cy-dx/2,12.55,cy+dx/2,gc,NA) +
    panelText(10.25,cy,ids,2.43,hjust=1) + panelText(cx,55,ids,2.43,angle=90,hjust=1) +
    panelLine(54.4,cy,98,cy,"#E7E9EA",.18)
  if(n<=12) p <- p + panelText(rep(cx,n),rep(cy,each=n),sprintf("%.2f",cm[ids,ids]),
              2.15,colour=ifelse(idx(c(cm[ids,ids]))>61,"white","#342331"))
  tx <- ty <- numeric(n-1)
  for(i in seq_len(n-1)) {
    a <- tree$merge[i,]
    u <- vapply(a,function(j)if(j<0) cx[match(-j,tree$order)] else tx[j],numeric(1))
    v <- vapply(a,function(j)if(j<0) 10.7 else ty[j],numeric(1))
    tx[i] <- mean(u)
    ty[i] <- 10.7-9*tree$height[i]/max(tree$height)
    p <- p + panelLine(u,v,u,ty[i],"#394652") + panelLine(u[1],ty[i],u[2],ty[i],"#394652")
  }
  for(i in 1:2) {
    left <- 56+22*(i-1)
    scores <- pc$x[ids,i]
    m <- max(abs(scores))
    fx <- evMap(c(-m,m),left,left+19)
    b <- evTicks(c(-m,m),4)
    p <- p + panelText(left+9.5,10,sprintf("PC%d  (%.1f%%)",i,frac[i]),2.65,fontface="bold") +
      panelLine(fx(0),13,fx(0),54,"grey50") +
      panelLine(fx(0),cy,fx(scores),cy,gc,min(1.15,dx*.58)) +
      ggplot2::annotate("point",x=fx(scores),y=-cy,colour=gc,size=min(2.25,dx*1.1)) +
      panelLine(left,54,left+19,54) + panelLine(fx(b),54,fx(b),54.55) +
      panelText(fx(b),56,b,2.3)
  }
  i <- seq_len(101)
  p <- p + panelText(76,59,"Principal component score",2.54) +
    panelText(1,1.25,"Pearson r",2.46,hjust=0,fontface="bold") +
    panelBox(1,3+.065*(i-1),2.5,3.03+.065*i,rev(cmap),NA) +
    panelText(3.45,c(3,6.25,9.5),format(c(1,mean(rng),rng[1]),digits=3),2.25,hjust=0)
  for(i in seq_along(pal)) {
    u <- 56+(i-1)%%3*14
    v <- 2.1+floor((i-1)/3)*3.1
    p <- p + panelBox(u,v-.68,u+1.36,v+.68,pal[i],NA) + panelText(u+2,v,names(pal)[i],2.46,hjust=0)
  }
  if(length(pal)<3) p <- p + panelText(98,2.1,paste(format(nrow(x),big.mark=","),"genes"),2.38,hjust=1)
  evReturn(p,scores=pc$x,variance=frac,correlation=cm,order=ids,group=group)
}

evidenceSurv <- function(x,palette) {
  d <- x$data
  f <- x$fit
  z <- x$cox
  g <- as.character(x$summary$group)
  cols <- palette(2,evColour)
  if (length(g)!=2 || !length(f$time) || max(f$time)<=0 ||
      !all(is.finite(c(z$hr,z$lower,z$upper))) || z$status!="ok")
    stop("A two-group fit with a finite continuous Cox estimate is required.")
  days <- range(0,f$time)
  tt <- evTicks(days,5)
  risk <- sapply(tt,function(t)vapply(g,function(a)sum(d$group==a & d$time>=t),numeric(1)))
  dimnames(risk) <- list(g,tt)
  curves <- data.frame(group=rep(g,f$strata),time=f$time,s=f$surv,censor=f$n.censor)
  vals <- sort(d$value)
  fx <- evMap(days,13,96)
  fy <- evMap(c(0,1),43,9)
  q <- seq(0,1,.25)
  if(!length(f$lower) || !length(f$upper)) stop("Supply a survival fit with confidence limits.")
  p <- panelPage(60) +
    panelText(13,2.1,paste(x$measurement,"expression"),2.92,fontface="bold",hjust=0) +
    panelText(96,2.1,sprintf("%d patients     %d events     Log-rank P = %.3g",nrow(d),sum(d$event),x$logrank_p),2.63,hjust=1) +
    panelText(13,5.7,sprintf("Unadjusted Cox model per SD     HR %.2f  (95%% CI %.2f-%.2f)",z$hr,z$lower,z$upper),2.64,hjust=0) +
    panelText(96,5.7,sprintf("Split at %.2f     Shading %.0f%% CI     + Censored",x$cutoff,100*f$conf.int),2.39,hjust=1) +
    panelText(3,26,paste(x$endpoint,"(%)"),2.69,angle=90) +
    panelLine(13,fy(q),12.35,fy(q)) + panelText(11.45,fy(q),100*q,2.49,hjust=1) +
    panelLine(fx(tt),43,fx(tt),43.65) + panelText(fx(tt),44.95,tt,2.49) +
    panelText(54.5,47.85,paste0("Time (",x$unit,")"),2.58) +
    panelText(1.5,49.7,"Number at risk",2.5,hjust=0,fontface="bold")
  # Show the continuous estimate and its null reference inline with the printed CI.
  hx <- evMap(grDevices::extendrange(log(c(z$lower,z$upper,1)),f=.06),57,65)
  p <- p + panelLine(hx(0),4.6,hx(0),6.8,"grey45",.21,linetype=2) +
    panelLine(hx(log(z$lower)),5.7,hx(log(z$upper)),5.7,"#203A56",.42) +
    ggplot2::annotate("point",x=hx(log(z$hr)),y=-5.7,shape=15,size=1.65,colour="#203A56")
  # Duplicate step boundaries so limits change only at observed times.
  for(i in 1:2) {
    ix <- which(curves$group==g[i])
    xx <- fx(rep(c(0,f$time[ix]),each=2)[-1])
    lo <- fy(rep(c(1,f$lower[ix]),each=2)[-(length(xx)+1L)])
    hi <- fy(rep(c(1,f$upper[ix]),each=2)[-(length(xx)+1L)])
    ok <- is.finite(lo+hi)
    p <- p + ggplot2::annotate("polygon",x=c(xx[ok],rev(xx[ok])),y=-c(lo[ok],rev(hi[ok])),
                                fill=cols[i],alpha=.15,colour=NA)
  }
  p <- p + panelLine(13,43,96,43) + panelLine(13,43,13,9)
  for(i in 1:2) {
    a <- curves[curves$group==g[i],]
    y <- 49.3+3.8*i
    p <- p + ggplot2::geom_step(data=data.frame(x=fx(c(0,a$time)),y=-fy(c(1,a$s))),
            ggplot2::aes(.data$x,.data$y),colour=cols[i],linewidth=.54) +
      panelLine(1.5,y,4.8,y,cols[i],.75) +
      panelText(5.7,y,g[i],2.56,colour=cols[i],fontface="bold",hjust=0) +
      panelText(fx(tt),y,risk[i,],2.54)
    b <- a[a$censor>0,]
    if(nrow(b)) p <- p + ggplot2::annotate("point",x=fx(b$time),y=-fy(b$s),shape=3,
                                            size=1.35,stroke=.34,colour=cols[i])
  }
  evReturn(p,summary=x$summary,cutoff=x$cutoff,curves=curves,risk=risk,cox=z,logrank=x$logrank_p,
           values=vals,excluded=x$excluded)
}

evidenceStructure <- function(x,palette) {
  ca <- x$confidence
  if (!is.data.frame(ca) || nrow(ca)<3 || any(!is.finite(as.matrix(ca[,c("position","x","y","z","plddt")]))) ||
      anyDuplicated(ca$position)) stop("Supply a protein with unique AlphaFold coordinates.")
  ca <- ca[order(ca$position),]
  v <- x$variants
  if(is.null(v)) v <- structureVariants(x)
  v <- unique(v[v$status=="mapped",c("position","change","rsid"),drop=FALSE])
  dom <- x$domain
  if(!nrow(v) || !nrow(dom) || !all(v$position%in%ca$position))
    stop("Mapped variants, InterPro ranges and matching coordinates are required.")
  if(nrow(dom)>7 || nrow(v)>8) stop("Select up to seven ranges and eight mapped variants.")
  pal <- palette(4,c("#EB7929","#E4B02A","#50BACC","#1950A0"))
  col <- pal[1+(ca$plddt>=50)+(ca$plddt>=70)+(ca$plddt>=90)]
  v$plddt <- ca$plddt[match(v$position,ca$position)]
  v$overlap <- vapply(v$position,function(a)paste(dom$id[dom$start<=a & dom$end>=a],collapse="/"),"")
  v <- v[order(v$position),]
  len <- x$protein$length
  fx <- evMap(c(1,len),27,98)
  xyz <- as.matrix(ca[c("x","y","z")])
  if(all(apply(xyz,2,stats::sd)==0)) stop("Degenerate coordinates.")
  # Orthogonal principal axes preserve distances and centre the longest dimension horizontally.
  a <- stats::prcomp(xyz)$x
  pos <- match(v$position,ca$position)
  if(nrow(v)>1 && a[pos[1],1]>a[pos[length(pos)],1]) a[,1] <- -a[,1]
  sc <- min(52/diff(range(a[,1])),38/diff(range(a[,2])))
  px <- 50+(a[,1]-mean(range(a[,1])))*sc
  py <- 21-(a[,2]-mean(range(a[,2])))*sc
  ink <- rep(c("#B52350","#008667","#702C91","#965100","#361886","#BD4226","#894A79","#312426"),length.out=nrow(v))
  p <- panelPage(68) +
    panelText(1,2,x$protein$gene,3.5,hjust=0,fontface="bold") +
    panelText(1,5.3,paste(x$protein$accession,"  / ",len,"aa"),2.5,hjust=0) +
    panelText(1,8.3,"AlphaFold prediction",2.47,hjust=0) +
    panelText(82,2,"Local pLDDT",2.65,hjust=0,fontface="bold") +
    panelBox(82,4:7*2-4,83.7,4:7*2-2.05,rev(pal),NA) +
    panelText(85,4:7*2-3,c(">=90","70 to <90","50 to <70","<50"),2.23,hjust=0)
  # Interpolate only between consecutive observed alpha carbons.
  ids <- which(diff(ca$position)==1)
  if(!length(ids)) stop("No consecutive residues to draw.")
  start <- ids-1L
  stopAt <- ids+2L
  start[!start%in%ids] <- ids[!start%in%ids]
  stopAt[!(ids+1L)%in%ids] <- ids[!(ids+1L)%in%ids]+1L
  smooth <- function(v,t) {
    b <- v[ids]; c <- v[ids+1L]
    b+(c-b)*t^2*(3-2*t)+.5*t*(1-t)*((1-t)*(c-v[start])-t*(v[stopAt]-b))
  }
  t <- rep((0:4)/5,length(ids))
  ids <- rep(ids,each=5)
  start <- rep(start,each=5)
  stopAt <- rep(stopAt,each=5)
  dep <- smooth(a[,3],t+.1)
  tone <- grDevices::col2rgb(col[ids])/255
  shade <- function(f,light=0) {
    rgb <- tone*f+light*(1-tone)
    grDevices::rgb(rgb[1,],rgb[2,],rgb[3,])
  }
  # Sort short segments in depth order. Each carries a rim, body and highlight.
  ix <- order(dep)
  # Paint rims before highlights within each depth slice to keep the tube smooth.
  slices <- if(diff(range(dep))>0) cut(dep[ix],25,labels=FALSE) else rep(1,length(ix))
  painter <- order(rep(slices,each=3),rep(1:3,length(ix)))
  layer <- function(v) rep(v[ix],each=3)[painter]
  w <- rep(c(1.57,1.16,.34),length(ix))[painter]
  off <- rep(c(.07,0,-.16),length(ix))[painter]
  paint <- c(rbind(shade(.58)[ix],shade(1)[ix],shade(1,.5)[ix]))[painter]
  p <- p + panelLine(layer(smooth(px,t))+off,layer(smooth(py,t))+off,
            layer(smooth(px,t+.2))+off,layer(smooth(py,t+.2))+off,paint,w,lineend="round")
  side <- order(order(px[pos]))<=ceiling(nrow(v)/2)
  for(left in c(TRUE,FALSE)) {
    ii <- which(side==left)
    if(!length(ii)) next
    ii <- ii[order(py[pos[ii]])]
    yl <- 15+(seq_along(ii)-.5)*24/length(ii)
    xl <- if(left) 19 else 81
    anchor <- if(left) 1 else 0
    p <- p + panelLine(px[pos[ii]],py[pos[ii]],xl+if(left) 1.1 else -1.1,yl,"white",.65) +
      panelLine(px[pos[ii]],py[pos[ii]],xl+if(left) 1.1 else -1.1,yl,ink[ii],.28) +
      panelText(xl,yl-2.6,v$change[ii],2.8,colour=ink[ii],fontface="bold",hjust=anchor) +
      panelText(xl,yl,ifelse(is.na(v$rsid[ii]),"-",v$rsid[ii]),2.32,hjust=anchor) +
      panelText(xl,yl+2.3,sprintf("pLDDT %.2f",v$plddt[ii]),2.31,hjust=anchor)
  }
  ticks <- unique(c(1,evTicks(c(1,len),5),len))
  ticks <- c(1,ticks[ticks>len*.07 & ticks<len*.94],len)
  p <- p + ggplot2::annotate("point",x=px[pos],y=-py[pos],size=3.75,shape=21,stroke=.37,colour="white",fill=ink) +
    panelText(1,45.9,"Sequence position",2.58,fontface="bold",hjust=0) +
    panelBox(fx(ca$position-.5),45,fx(ca$position+.5),46.7,col,NA) +
    panelText(fx(ticks),48.2,ticks,2.32) +
    panelLine(fx(v$position),43,fx(v$position),45,ink,.4) +
    ggplot2::annotate("point",x=fx(v$position),y=-43,colour=ink,size=1.95)
  if(nrow(v)==1 || min(diff(v$position))/len>.07)
    p <- p + panelText(fx(v$position),41.35,v$change,2.3,colour=ink,fontface="bold")
  for(i in seq_len(nrow(dom))) {
    y <- 50+(i-.5)*15/nrow(dom)
    p <- p + panelText(1,y,stringr::str_wrap(dom$name[i],31),2.23,hjust=0) +
      panelBox(fx(dom$start[i]),y-5/nrow(dom),fx(dom$end[i]),y+5/nrow(dom),
               rep(c("#A1DED5","#BAD2EF","#DDD3EB"),length.out=nrow(dom))[i],NA) +
      panelText(25.8,y,dom$id[i],2.19,hjust=1)
  }
  p <- p + panelLine(fx(v$position),49.8,fx(v$position),65,ink,.32,linetype=2) +
    panelText(98,66.75,"InterPro ranges and predicted positions do not establish functional effects.",2.27,hjust=1)
  evReturn(p,coordinates=ca,variants=v,domains=dom,protein=x$protein,source=x$sources)
}
