# All marks in a panel share one coordinate system, measured from the top left.
panelPage <- function(height, pad = 0) {
  ggplot2::ggplot() +
    ggplot2::coord_fixed(xlim = c(0, 100), ylim = c(-height, pad), expand = FALSE) +
    ggplot2::theme_void(base_family = "Helvetica") +
    ggplot2::theme(plot.margin = ggplot2::margin(2, 2, 2, 2), legend.position = "none")
}

panelText <- function(x, y, text, size = 2.4, ...) {
  ggplot2::annotate("text", x = x, y = -y, label = text, size = size,
                    family = "Helvetica", lineheight = .98, ...)
}

panelLine <- function(x, y, end, bottom, colour = "black", width = .19, ...) {
  ggplot2::annotate("segment", x = x, xend = end, y = -y, yend = -bottom,
                    colour = colour, linewidth = width, ...)
}

panelBox <- function(x, y, end, bottom, fill = NA, colour = "black", width = .18) {
  ggplot2::annotate("rect", xmin = x, xmax = end, ymin = -bottom, ymax = -y,
                    fill = fill, colour = colour, linewidth = width)
}

panelKey <- function(v, palette, x, y, h, name) {
  # Use the same continuous scale for the key and the data, without binning the data.
  limit <- max(abs(v), na.rm = TRUE)
  if (limit == 0) limit <- 1
  i <- seq_len(100L)
  list(compositeFill(v, palette, name),
       ggplot2::annotate("rect", xmin = x, xmax = x+2.1, ymin = -y-h*i/100,
                         ymax = -y-h*(i-1)/100+.03, colour = NA,
                         fill = grDevices::colorRampPalette(c(palette[2], "#FFFEFA", palette[1]),
                                                           space = "Lab")(100)),
       panelBox(x,y,x+2.1,y+h),
       panelText(x+3, y+c(0,h/2,h), format(signif(c(limit,0,-limit),2),trim=TRUE),
                 2.12, hjust = 0),
       panelText(x+1, y-5, name, 2.22))
}

panelGsea <- function(data, title, metric, legend, colours) {
  curve <- data$curve
  row <- data$pathway
  genes <- data$displayed
  m <- data$tiles
  n <- nrow(genes)
  k <- nlevels(m$sample)
  N <- nrow(curve)
  rankX <- function(r) 28 + 45*(r-1)/(N-1)
  peak <- if (row$NES < 0) min(curve$runningScore) else max(curve$runningScore)
  yr <- range(curve$runningScore,0)
  scoreY <- function(s) 43 - 23 * (s-yr[1])/diff(yr)
  y <- scoreY(0)
  box <- c(max(26, min(rankX(genes$x))-1), min(75, max(rankX(genes$x))+1))
  rug <- rankX(data$hits$x)
  axis <- pretty(c(1,N), n = 3)
  axis <- axis[axis==floor(axis)]
  axis <- unique(c(1,axis[axis > .12*N & axis < .86*N],N))
  yt <- pretty(round(yr,7), n = 4)
  yt <- yt[yt >= yr[1] & yt <= yr[2]]
  h <- max(2.1,min(3.7,22/k))
  bottom <- 56 + k*h
  offset <- max(13, 1.3*max(nchar(genes$label)))
  cen <- 6 + 93*(seq_len(n)-.5)/n
  m$cx <- cen[match(m$gene, genes$gene)]
  m$cy <- -(56+(k-as.integer(m$sample)+.5)*h)
  curve$cx <- rankX(curve$x)
  curve$cy <- -scoreY(curve$runningScore)
  side <- if (row$NES > 0) 63 else 39
  panelPage(bottom+offset+5) +
    ggplot2::annotate("polygon", x = c(box,99,6), y = -c(47,47,56,56), fill = "#EAEAEA") +
    panelText(c(38,63),3,c("Higher rank","Lower rank"),2.45) +
    panelLine(c(49,52),6,c(28,73),6,arrow = grid::arrow(length = grid::unit(1.2,"mm"),type="closed")) +
    panelBox(26,8,75,47) + panelLine(26,16,75,16) +
    panelText(50.5,12,stringr::str_wrap(title,32),2.35) +
    panelLine(26,scoreY(yt),25,scoreY(yt)) +
    panelText(24,scoreY(yt),format(round(yt,6),trim=TRUE),2.1,hjust=1) +
    panelText(15,31.5,"Enrichment score",2.5,angle=90) +
    panelLine(28,scoreY(peak),73,scoreY(peak),"#E34C48",.18,linetype=2) +
    ggplot2::geom_path(data = curve,ggplot2::aes(.data$cx,.data$cy),linewidth=.27,colour="#00AE34") +
    panelLine(28,y,73,y) + panelLine(rug,y-1.6,rug,y+1.6,"#444444",.15) +
    panelBox(box[1],y-2,box[2],y+2,colour="#892586",width=.28) +
    panelText(side,if (row$NES>0) c(23,27) else c(35,39),
              c(paste(if (metric=="p.adjust") "Adj. P" else metric,"=",format(row[[metric]],digits=2)),sprintf("NES = %.2f",row$NES)),2.2) +
    panelText(rankX(axis),49.2,format(axis,big.mark=",",trim=TRUE),2.05) +
    panelText(50,53,"Gene rank",2.35) +
    panelKey(m$value,colours,87,33,12,stringr::str_wrap(legend,14)) +
    ggplot2::geom_tile(data=m,ggplot2::aes(.data$cx,.data$cy,fill=.data$value),
                       width=93/n,height=h,colour="#222222",linewidth=.15) +
    panelText(3,(56+bottom)/2,"Samples",2.35,angle=90) +
    panelText(cen,bottom+.65,genes$label,2.12,angle=90,hjust=1,fontface="italic") +
    panelText(52,bottom+offset+2,sprintf("%d of %d leading-edge genes    /    %d hits    /    %d samples    /    %d missing cells",
      n,nrow(data$leading),nrow(data$hits),k,sum(is.na(m$value))),2.13)
}

# The built-in map uses one anchor for each reaction, not for each gene.
# Shared enzymes (DLD) retain a row at both of their reactions.
panelCarbon <- function(tiles, colours, cutoff, hasP) {
  contrasts <- unique(tiles$contrast)
  k <- length(contrasts)
  if (k > 6) stop("Use the table layout for more than six contrasts.", call. = FALSE)
  keys <- paste(tiles$from,tiles$to,sep="\r")
  index <- match(keys,unique(keys))
  step <- seq_len(nrow(tiles)/k)
  reaction <- index[step]
  count <- tabulate(reaction,nbins=21)
  stopifnot(identical(count,c(4L,1L,3L,3L,1L,1L,1L,2L,2L,2L,2L,1L,4L,1L,1L,4L,3L,3L,4L,1L,1L)))
  # Glycolysis and the two branches converge on pyruvate.
  blue <- "#377AD4"
  arrow <- grid::arrow(length=grid::unit(1.35,"mm"),type="open")
  flow <- function(a,b,c,d) panelLine(a,b,c,d,blue,.22,arrow=arrow)
  stages <- c(14,29,38,50,64,74,83,92,101,110)
  metabolites <- c("Glucose","Glucose 6-P","Fructose 6-P","Fructose 1,6-BP",
                   "Glyceraldehyde 3-P","1,3-BPG","3-PG","2-PG","PEP","Pyruvate")
  # Half-steps flank the circular sequence OAA -> citrate -> ... -> malate.
  theta <- (-112.5+45*(0:7))*pi/180
  tx <- 46+15*cos(theta)
  tx[c(1,8,7,6)] <- c(36,32,32,37)
  tx[c(2,3,4,5)] <- c(55,60,60,55)
  ty <- 159+19*sin(theta)
  nodes <- c("Oxaloacetate","Citrate","Isocitrate","2-Oxoglutarate",
             "Succinyl-CoA","Succinate","Fumarate","Malate")
  anchors <- c(21.5,33.5,44,56,63,69,78.5,87.5,96.5,105.5,
               115,122,127,136,145,155,167,184,169,158,148)
  left <- c(12,19,20,21)
  dx <- rep(77,21)
  dx[left] <- 9
  dx[18] <- 42
  w <- min(4, 14/k)
  height <- 2.86
  tiles$px <- dx[index] + (match(tiles$contrast,contrasts)-.5)*w
  tiles$py <- -(anchors[index]+rep(seq_along(step)-cumsum(count)[reaction]+
                       (count[reaction]-1)/2,k)*height)
  tiles$mark <- ifelse(is.na(tiles$value),"-",ifelse(tiles$significant,"x",
                       ifelse(hasP & is.na(tiles$padj),"o","")))
  contrasts <- gsub("[[:space:]]+", " ", contrasts)
  axis <- dx[1]+(seq_len(k)-.5)*w
  pad <- max(0, max(nchar(contrasts))*1.4-10)
  p <- panelPage(192,pad) +
    panelBox(94,12,99,139,colour="#B8B8B8") +
    panelBox(94,139,99,189,colour="#B8B8B8") +
    panelText(96.5,c(75,164),c("Glycolysis and pyruvate metabolism","TCA cycle"),
              2.7,angle=90,fontface="bold") +
    panelLine(22,11.8,92,11.8,blue,.18,linetype=2) +
    panelText(39,stages,metabolites,2.65) +
    flow(39,stages[-10][-4]+2.2,39,stages[-1][-4]-2.2) +
    flow(c(39,37),c(52,52),c(39,15),c(61.8,60.4)) +
    panelText(12,64,"Dihydroxyacetone\nphosphate",2.45) +
    flow(23,64,26.6,64) +
    flow(c(41,39,36),c(112,112,112),c(53,44,29),c(118,127,ty[1]-2.5)) +
    panelText(c(55,44),c(121,130),c("Lactate","Acetyl-CoA"),2.65) +
    panelLine(44,132,46,ty[1],blue,.22) +
    panelText(tx,ty,nodes,2.35) +
    panelKey(tiles$value,colours,7,19,24,"log2FC") +
    panelText(2,48,if (hasP) paste("x   Adjusted P <",cutoff) else " ",2.05,hjust=0) +
    panelText(2,51,"-   Missing effect",2.05,hjust=0)
  if (hasP && any(tiles$mark=="o"))
    p <- p + panelText(2,54,"o   Missing adjusted P",2.05,hjust=0)
  # Protect the text at the ends of the short horizontal arrows.
  gaps <- c(8.4,4.4,5.3,7.8,7.4,5.7,5.6,4.5)
  for (i in 1:8) {
    j <- i%%8+1
    a <- tx[j]-tx[i]
    b <- ty[j]-ty[i]
    start <- min(gaps[i]/abs(a),2.35/abs(b))
    stopAt <- min(gaps[j]/abs(a),2.35/abs(b))
    if (i %in% c(1,5)) {
      start <- min(start,.44)
      stopAt <- min(stopAt,.44)
    }
    p <- p + flow(tx[i]+start*a,ty[i]+start*b,tx[j]-stopAt*a,ty[j]-stopAt*b)
  }
  p <- p + panelText(axis,10.8,contrasts,2.1,angle=90,hjust=0) +
    ggplot2::geom_tile(data=tiles,ggplot2::aes(.data$px,.data$py,fill=.data$value),
                       height=height,width=w,colour="#999999",linewidth=.15) +
    panelText(dx[reaction]-.9,-tiles$py[step],tiles$label[step],2.18,hjust=1,fontface="italic") +
    panelText(tiles$px,-tiles$py,tiles$mark,2.05)
  p
}

panelVolcano <- function(data, metric, cutoff, effect, span, colours, size, alpha, labels) {
  d <- data$points
  z <- d[!d$outside, ]
  if (!nrow(z)) stop("No genes inside x_limit.", call. = FALSE)
  logp <- function(p) -log10(pmax(p, .Machine$double.xmin))
  barMax <- max(1,logp(c(data$up$p.adjust,data$down$p.adjust)))
  maximum <- max(z$height, logp(cutoff))*1.08
  x <- function(a) 54+44*a/span
  n <- max(4,NROW(data$up),NROW(data$down))
  base <- 6+n*7
  y <- function(h) base+86-73*h/maximum
  ticks <- pretty(c(0,maximum),5)
  ticks <- ticks[ticks>=0 & ticks<maximum]
  fc <- pretty(c(-span,span),5)
  fc <- fc[abs(fc)<=span]
  bars <- pretty(c(0,barMax),3)
  bars <- bars[bars>=0 & bars<=barMax]
  p <- panelPage(base+102)
  for (side in c("down","up")) {
    terms <- data[[side]]
    start <- if (side=="down") 10 else x(effect)
    end <- if (side=="down") x(-effect) else 98
    width <- end-start
    if (width < 27)
      stop("Use a larger x_limit to leave space for both ORA panels.", call.=FALSE)
    col <- if (side=="down") "#F9EDF1" else "#ECF1F6"
    ink <- if (side=="down") "#EBB2C3" else "#BECEDD"
    nDE <- sum(d$side==side)
    used <- if (!is.null(terms) && is.numeric(terms$Count) && is.numeric(terms$GeneRatio))
      unique(round(terms$Count/terms$GeneRatio)) else NULL
    heading <- paste0(if (side=="down") "Down" else "Up","   ",nDE," genes",
                      if (length(used)==1 && is.finite(used)) paste0("   /   ",used," in ORA"))
    p <- p + panelBox(start,base,end,y(logp(cutoff)),col,NA) +
      panelText(start,2.6,heading,2.25,fontface="bold",hjust=0) +
      panelLine(start,base,end,base) +
      panelLine(start+width*bars/barMax,base,start+width*bars/barMax,base+1) +
      panelText(start+width*bars/barMax,base+2.9,bars,2) +
      panelText((start+end)/2,base+6.2,"-log10(adjusted P)",2.12)
    if (is.null(terms)) {
      p <- p + panelText((start+end)/2,base/2,"No terms displayed",2.2)
    } else {
      center <- 6+(seq_len(nrow(terms))-.5)*7
      p <- p + panelBox(start,center-3.15,start+width*logp(terms$p.adjust)/barMax,
                        center+3.15,ink,NA) +
        panelText(start+.55,center,stringr::str_wrap(terms$Description,floor(width*.91)),2.05,hjust=0)
    }
  }
  z$px <- x(z$fc)
  z$py <- -y(z$height)
  z$ink <- ifelse(z$p>=cutoff,colours["other"],
                  ifelse(z$side=="other","#73ADCE",colours[z$side]))
  p <- p +
    ggplot2::geom_point(data=z,ggplot2::aes(.data$px,.data$py,colour=.data$ink),
                        size=size,alpha=alpha,stroke=0) +
    ggplot2::scale_colour_identity() +
    panelLine(10,y(0),98,y(0)) + panelLine(10,y(0),10,y(maximum)) +
    panelLine(x(fc),y(0),x(fc),y(0)+1) + panelText(x(fc),y(0)+3,fc,2.1) +
    panelLine(9,y(ticks),10,y(ticks)) + panelText(8,y(ticks),ticks,2.1,hjust=1) +
    panelText(54,y(0)+6.7,"log2 fold change",2.5) +
    panelText(2,y(maximum/2),if (metric=="pvalue") "-log10(P)" else "-log10(adjusted P)",2.5,angle=90) +
    panelLine(10,y(logp(cutoff)),98,y(logp(cutoff)),width=.17,linetype=2) +
    panelLine(x(c(-effect,effect)),base+5,x(c(-effect,effect)),y(0),width=.17,linetype=2) +
    panelText(54,y(0)+12,sprintf("%d tested     /     %s < %g     /     |log2FC| > %g     /     %d outside view",
       nrow(d),metric,cutoff,effect,sum(d$outside)),2.1)
  # Order labels by height and give each side a separate rail outside the cloud.
  for (side in c(-1,1)) {
    lab <- z[z$gene %in% labels & if (side<0) z$fc<0 else z$fc>=0, ]
    if (!nrow(lab)) next
    lab <- lab[order(lab$py),]
    target <- lab$py
    for (i in seq_along(target)) target[i] <- max(target[i],if(i==1) -y(0)+2 else target[i-1]+3.3)
    target <- target-max(0,max(target)+y(maximum)+1)
    direct <- ifelse(lab$px < 25, 1, ifelse(lab$px > 83, -1, side))
    edge <- lab$px+5*direct
    p <- p + panelLine(lab$px,-lab$py,edge,-target,"#555555",.14) +
      panelText(edge+direct*.75,-target,lab$gene,2.15,fontface="italic",hjust=ifelse(direct<0,1,0))
  }
  p
}
