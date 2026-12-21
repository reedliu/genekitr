# Personal KEGG cache. The only variable part sent to REST is a validated ID.
pathwayFetch <- function(id, ext) {
  suffix <- switch(ext, xml="/kgml", txt="", png="/image")
  url <- paste0("https://rest.kegg.jp/get/",id,suffix)
  h <- curl::new_handle(timeout=45,connecttimeout=10,followlocation=FALSE)
  response <- curl::curl_fetch_memory(url,handle=h)
  if(response$status_code!=200L || !length(response$content))
    stop("KEGG could not supply ",id,suffix," (HTTP ",response$status_code,").")
  response$content
}

pathwayFiles <- function(id,native,cache,offline) {
  ext <- c("xml","txt",if(native)"png")
  if(!is.character(cache) || length(cache)!=1L || is.na(cache) || !nzchar(cache))
    stop("Supply a local directory for cache.")
  if(!is.logical(offline) || length(offline)!=1L || is.na(offline)) stop("Use TRUE or FALSE for offline.")
  paths <- stats::setNames(file.path(cache,paste0(id,".",ext)),ext)
  absent <- !file.exists(paths)
  if(any(absent) && offline) stop("Offline: missing ",paste(basename(paths[absent]),collapse=", "))
  if(any(absent)) {
    if(!dir.exists(cache) && !dir.create(cache,recursive=TRUE)) stop("Cannot create pathway cache.")
    for(k in names(paths)[absent]) {
      Sys.sleep(.36)
      raw <- pathwayFetch(id,k)
      if(k=="xml") {
        doc <- xml2::read_xml(raw,options="NONET")
        if(!identical(xml2::xml_attr(doc,"name"),paste0("path:",id))) stop("Unexpected KEGG map.")
      }
      if(k=="txt" && !grepl(paste0("^ENTRY +",id," +"),rawToChar(raw))) stop("Unexpected KEGG annotation.")
      if(k=="png") invisible(png::readPNG(raw,native=TRUE))
      tmp <- tempfile(tmpdir=cache)
      on.exit(unlink(tmp),add=TRUE)
      writeBin(raw,tmp)
      if(!file.rename(tmp,paths[k])) stop("Unable to save ",paths[k])
    }
  }
  paths
}

pathwayFields <- function(lines,field) {
  header <- trimws(substr(lines,1,12))
  rows <- which(header==field)
  if(!length(rows)) return(character())
  i <- seq.int(rows[1],min(c(which(header!="" & seq_along(header)>rows[1]),length(lines)+1L))-1L)
  trimws(substring(lines[i],13))
}

pathwayKGML <- function(id,paths,native) {
  root <- xml2::read_xml(paths[["xml"]],options="NONET")
  attrx <- xml2::xml_attr
  flat <- readLines(paths[["txt"]],warn=FALSE,encoding="UTF-8")
  org <- sub("[0-9]+$","",id)
  if(!identical(attrx(root,"name"),paste0("path:",id)) ||
     !identical(attrx(root,"org"),org) || !length(flat) ||
     !grepl(paste0("^ENTRY +",id," +"),flat[1]))
    stop("Pathway ID and local files disagree. Check your cache.")
  gene <- pathwayFields(flat,"GENE")
  compound <- pathwayFields(flat,"COMPOUND")
  first <- function(x) sub("[[:space:]].*$","",x)
  rest <- function(x) trimws(sub("^[^[:space:]]+[[:space:]]+","",x))
  symbols <- stats::setNames(sub(";.*$","",rest(gene)),paste0(org,":",first(gene)))
  symbols[!grepl(";",gene)] <- NA_character_
  compounds <- stats::setNames(rest(compound),first(compound))
  e <- xml2::xml_find_all(root,"./entry[@type='gene']")
  if(!length(e)) stop("No species-specific gene entries in this map.")
  genes <- strsplit(attrx(e,"name"),"[[:space:]]+")
  keys <- attrx(e,"id")
  g <- xml2::xml_find_first(e,"./graphics")
  nodes <- data.frame(node=rep(keys,lengths(genes)),kegg=unlist(genes,use.names=FALSE))
  nodes$gene <- unname(symbols[nodes$kegg])
  if(any(!startsWith(nodes$kegg,paste0(org,":")))) stop("Unexpected species in KEGG gene entries.")
  for (k in c("x","y","width","height"))
    nodes[[k]] <- as.numeric(attrx(g,k))[match(nodes$node,keys)]
  if (native && (any(attrx(g,"type")!="rectangle") || anyNA(nodes[c("x","y","width","height")])))
    stop("Native layout requires rectangular gene nodes with coordinates.")
  r <- xml2::xml_find_all(root,"./reaction")
  r <- r[attrx(r,"id") %in% keys]
  if(!length(r) && !native) stop("No gene-linked metabolic reactions. Use layout = 'native' for this pathway.")
  rx <- data.frame(node=attrx(r,"id"),reaction=gsub("rn:","",attrx(r,"name")),
                   direction=attrx(r,"type"))
  if(any(!rx$direction %in% c("reversible","irreversible"))) stop("Unknown reaction direction.")
  for(side in c("substrate","product")) {
    parts <- lapply(r,function(row) attrx(xml2::xml_find_all(row,paste0("./",side)),"name"))
    if(any(!lengths(parts))) stop("Missing reaction endpoints in KGML.")
    rx[[paste0(side,"_id")]] <- vapply(parts,paste,collapse=" + ",FUN.VALUE="")
    rx[[side]] <- vapply(parts,function(a) {
      label <- compounds[sub("^[^:]+:","",a)]
      label[is.na(label)] <- a[is.na(label)]
      paste(label,collapse=" + ")
    },"")
  }
  list(id=id,title=attrx(root,"title"),nodes=nodes,rx=rx,
       kgml_reactions=length(xml2::xml_find_all(root,"./reaction")),
       version=data.frame(file=basename(paths),modified=format(file.mtime(paths),tz="UTC",usetz=TRUE),
                          sha256=vapply(paths,digest::digest,"",algo="sha256",file=TRUE)),
       source=paste0("https://www.kegg.jp/pathway/",id),
       annotation_only=setdiff(names(symbols),nodes$kegg))
}

pathwayEffects <- function(map,x,padj,cutoff,native) {
  n <- map$nodes
  if(!native) n <- n[n$node %in% map$rx$node,,drop=FALSE]
  keys <- unique(n[c("kegg","gene")])
  rn <- rownames(x)
  # Prefer exact symbols. Never collapse two input rows for a single KEGG gene.
  hit <- cbind(match(keys$kegg,rn),match(sub("^[^:]+:","",keys$kegg),rn),match(keys$gene,rn))
  if(any(rowSums(!is.na(hit))>1L)) stop("Multiple input IDs for one KEGG gene. Use one row per gene.")
  i <- apply(hit,1L,function(a) a[!is.na(a)][1L])
  if(anyDuplicated(i[!is.na(i)])) stop("An input maps to multiple genes. Use KEGG gene IDs.")
  if(all(is.na(i))) stop("No matching genes. Check the organism and exact symbols, Entrez or KEGG IDs.")
  keys$matched <- rn[i]
  keys$label <- ifelse(is.na(keys$gene),keys$kegg,keys$gene)
  d <- keys[rep(seq_len(nrow(keys)),ncol(x)),,drop=FALSE]
  d$contrast <- rep(colnames(x),each=nrow(keys))
  d$value <- as.vector(x[i,,drop=FALSE])
  d$padj <- if(is.null(padj)) NA_real_ else as.vector(padj[i,,drop=FALSE])
  d$significant <- !is.na(d$value) & !is.na(d$padj) & d$padj<cutoff
  if(!any(is.finite(d$value))) stop("No observed effects for the mapped genes.")
  d
}

pathwayKegg <- function(x,padj,cutoff,colour,title,layout,pathway,cache,offline) {
  if(!is.character(pathway) || length(pathway)!=1L || is.na(pathway) ||
     !grepl("^[a-z]{3,4}[0-9]{5}$",pathway) || grepl("^(map|org)",pathway))
    stop("Use an organism-specific pathway ID such as hsa00071 or mmu00250.")
  if(!requireNamespace("xml2",quietly=TRUE)) stop("Install xml2 to read KEGG pathways.")
  native <- layout=="native"
  if(native && !requireNamespace("png",quietly=TRUE)) stop("Install png for the native map.")
  if(ncol(x)>6L) stop("Select up to six contrasts for a KEGG pathway.")
  if(!is.null(padj)) {
    checkPlotMatrix(padj)
    if(!setequal(rownames(padj),rownames(x)) || !setequal(colnames(padj),colnames(x)) ||
       any(padj<0 | padj>1,na.rm=TRUE)) stop("Match padj to x and use probabilities in [0,1].")
    padj <- padj[rownames(x),colnames(x),drop=FALSE]
  }
  if(length(cutoff)!=1L || !is.numeric(cutoff) || !is.finite(cutoff) || cutoff<=0 || cutoff>1)
    stop("Choose a cutoff in (0,1].")
  paths <- pathwayFiles(pathway,native,cache,offline)
  map <- pathwayKGML(pathway,paths,native)
  d <- pathwayEffects(map,x,padj,cutoff,native)
  if(is.null(title)) title <- map$title
  p <- if(native) pathwayNative(map,d,colour,title,paths[["png"]]) else
    pathwayReactions(map,d,colour,title,if(!is.null(padj))cutoff)
  attr(p,"plot_data") <- d
  attr(p,"pathway") <- map
  p
}

# Measure Helvetica on a private device, independent of the RStudio plot pane.
# Widths are in the panel's coordinate system (100 units per 183 mm page).
pathwayWrap <- function(text, width, size = 2.35) {
  chars <- unique(unlist(strsplit(text, "", fixed = TRUE)))
  grDevices::pdf(NULL, family = "Helvetica", pointsize = 12)
  on.exit(grDevices::dev.off())
  widths <- stats::setNames(graphics::strwidth(chars, units = "inches") * 72 / 12 *
                              size / 1.77, chars)
  vapply(text, function(s) {
    x <- strsplit(s, "", fixed = TRUE)[[1]]
    out <- character()
    while (sum(widths[x]) > width) {
      end <- max(1L, sum(cumsum(widths[x]) <= width))
      breaks <- which(x[seq_len(end)] %in% c(" ", "-", ",", "/"))
      if (length(breaks) && max(breaks) >= end/2) end <- max(breaks)
      out <- c(out, trimws(paste(x[seq_len(end)], collapse = "")))
      x <- x[-seq_len(end)]
    }
    paste(c(out, trimws(paste(x, collapse = ""))), collapse = "\n")
  }, "", USE.NAMES = FALSE)
}

# Retain every gene attached to the same reaction, including repeated node IDs.
pathwayReactions <- function(map,d,colour,title,cutoff) {
  rx <- map$rx
  key <- paste(rx$reaction,rx$direction,rx$substrate_id,rx$product_id)
  r <- rx[!duplicated(key),,drop=FALSE]
  nodes <- split(map$nodes$kegg,map$nodes$node)
  sets <- lapply(split(rx$node,factor(key,levels=unique(key))), function(ids)
    sort(unique(unlist(nodes[ids],use.names=FALSE))))
  signatures <- vapply(sets,paste,collapse=" ","")
  r$group <- match(signatures,unique(signatures))
  r$rid <- gsub(" ","\n",r$reaction,fixed=TRUE)
  r$y <- numeric(nrow(r))
  cn <- unique(d$contrast)
  count <- length(cn)
  # Compare one and two columns at fixed type size. Only fold if height improves.
  lines <- function(x) 1L+stringi::stri_count_fixed(x,"\n")
  groups <- split(seq_len(nrow(r)),r$group)
  measure <- function(blocks) {
    w <- if(blocks==2L) max(1.85,min(3.2,9/count)) else min(4.1,15/count)
    label <- if(blocks==2L) 9.5 else 13
    stride <- count*w+label+1.6
    front <- 100-blocks*stride
    mid <- (front+6)/2
    left <- pathwayWrap(r$substrate,mid-12.5)
    right <- pathwayWrap(r$product,front-mid-6)
    rh <- pmax(lines(left),lines(right),lines(r$rid))
    heights <- vapply(groups,function(ii) max(sum(rh[ii]),ceiling(length(sets[[ii[1]]])/blocks)),0)
    list(w=w,stride=stride,front=front,mid=mid,left=left,right=right,rh=rh,
         heights=heights,blocks=blocks,label=label)
  }
  a <- measure(1L)
  b <- measure(2L)
  if(sum(b$heights) < .94*sum(a$heights) &&
     all(lines(pathwayWrap(d$label,b$label))==1L)) a <- b
  w <- a$w
  front <- a$front
  mid <- a$mid
  r$left <- a$left
  r$right <- a$right
  rh <- a$rh
  dy <- 1.72
  y <- max(13,3+max(nchar(cn))*.96)
  top <- y
  genes <- brackets <- vector("list",length(groups))
  for(k in seq_along(groups)) {
    ii <- groups[[k]]
    g <- sets[[ii[1]]]
    # Keep short sets in a single block when the reaction text is already taller.
    per <- if(length(g)<=sum(rh[ii])) length(g) else ceiling(length(g)/a$blocks)
    high <- a$heights[k]*dy
    r$y[ii] <- y+high/2+dy*(cumsum(rh[ii])-rh[ii]/2-sum(rh[ii])/2)
    j <- seq_along(g)-1
    genes[[k]] <- data.frame(kegg=g,group=k,block=j%/%per,
      y=y+high/2+dy*(j%%per+.5-per/2))
    brackets[[k]] <- data.frame(a=y+.04,b=y+high-.04)
    y <- y+high+.42
  }
  gene <- do.call(rbind,genes)
  bars <- do.call(rbind,brackets)
  h <- y+3.5
  start <- front+(seq_len(a$blocks)-1)*a$stride
  xc <- (seq_along(cn)-.5)*w
  cells <- merge(gene,d,by="kegg",sort=FALSE)
  cells$cx <- start[cells$block+1]+xc[match(cells$contrast,cn)]
  cells$cy <- -cells$y
  v <- max(abs(d$value),na.rm=TRUE)
  if (!v) v <- 1
  ramp <- grDevices::colorRampPalette(c(colour[1],"#FFFEFA",colour[2]),space="Lab")(100)
  q <- seq_len(100)
  p <- panelPage(h) +
    panelText(1,1.65,title,3.12,fontface="bold",hjust=0) +
    panelText(1,4.65,sprintf("%s    /    %d reaction groups    /    %d of %d genes matched",
      map$id,nrow(r),length(unique(d$kegg[!is.na(d$matched)])),length(unique(d$kegg))),2.38,hjust=0) +
    panelText(1,7.8,paste("Grey = missing effect",if(!is.null(cutoff))
       paste("    Dot = adjusted P <",cutoff,"    Ring = missing P")),2.25,hjust=0) +
    panelBox(43+(q-1)*.115,4.25,43+q*.115,5.55,ramp,NA) +
    panelText(48.75,2.5,"log2 FC",2.33) +
    panelText(c(43,48.75,54.5),7,signif(c(-v,0,v),2),2.26) +
    panelText(1,top-1.8,"Reaction",2.44,fontface="bold",hjust=0) +
    panelText(mid-3.6,top-1.8,"Substrate",2.44,fontface="bold",hjust=1) +
    panelText(mid+3.6,top-1.8,"Product",2.44,fontface="bold",hjust=0) +
    panelText(start+count*w+.8,top-1.8,rep("Gene",a$blocks),2.44,fontface="bold",hjust=0) +
    panelText(as.vector(outer(xc,start,"+")),top-1,rep(cn,a$blocks),2.28,hjust=0,angle=90) +
    panelLine(1,top-.35,99,top-.35,"#35465B",.23) +
    panelLine(1,bars$b+.25,99,bars$b+.25,"#D5DFE6",.14) +
    panelLine(front-1,bars$a,front-1,bars$b,"#8197A6",.22) +
    panelLine(front-1,c(bars$a,bars$b),front-.37,c(bars$a,bars$b),"#8197A6",.22) +
    panelText(1,r$y,r$rid,2.19,hjust=0,colour="#426584") +
    panelText(mid-3.6,r$y,r$left,2.29,hjust=1) +
    panelText(mid+3.6,r$y,r$right,2.29,hjust=0) +
    panelText(start[gene$block+1]+count*w+.8,gene$y,d$label[match(gene$kegg,d$kegg)],2.32,hjust=0,fontface="italic") +
    ggplot2::geom_tile(data=cells,ggplot2::aes(.data$cx,.data$cy,fill=.data$value),
                       width=w,height=dy,colour="white",linewidth=.2) +
    compositeFill(d$value,colour,"log2 FC") +
    panelText(1,h-1.4,"Arrows follow KEGG reactions. RNA changes alone cannot establish flux.",2.22,hjust=0)
  for(b in c(TRUE,FALSE)) {
    yy <- r$y[(r$direction=="reversible")==b]
    if(length(yy)) p <- p + panelLine(mid-2.6,yy,mid+2.6,yy,if(b)"#177D81" else "#35465B",.25,
      arrow=grid::arrow(length=grid::unit(1.25,"mm"),type="closed",ends=if(b)"both" else "last"))
  }
  if(!is.null(cutoff)) {
    i <- which(cells$significant | (is.na(cells$padj) & !is.na(cells$value)))
    if(length(i)) p <- p + ggplot2::annotate("point",x=cells$cx[i],y=cells$cy[i],
      shape=ifelse(cells$significant[i],16,1),size=.92,stroke=.3,
      colour=ifelse(abs(cells$value[i])>v*.69,"white","#192437"))
  }
  attr(p,"reaction_tiles") <- cells
  attr(p,"reaction_rows") <- r
  attr(p,"size_mm") <- c(width=183,height=ceiling(1.81*h+2))
  p
}

pathwayNative <- function(map,d,colour,title,file) {
  img <- png::readPNG(file,native=TRUE)
  w <- ncol(img)
  h <- nrow(img)
  n <- map$nodes
  if(any(n$x-n$width/2<0 | n$y-n$height/2<0 | n$x+n$width/2>w | n$y+n$height/2>h))
    stop("KGML coordinates do not fit the KEGG image.")
  cn <- unique(d$contrast)
  n$col <- stats::ave(seq_len(nrow(n)),n$node,FUN=seq_along)
  n$total <- stats::ave(n$col,n$node,FUN=length)
  # A shared number identifies identical gene lists in left-to-right order.
  entry <- unique(n$node)
  signatures <- vapply(split(n$kegg,factor(n$node,levels=entry)),paste,collapse=" ","")
  gene_sets <- unique(signatures)
  n$index <- match(signatures[match(n$node,entry)],gene_sets)
  # Enlarge every node in the key. Do not split a gene set between columns.
  key <- n[!duplicated(n[c("index","kegg")]),c("index","kegg","col")]
  key <- key[order(key$index,key$col),]
  counts <- tabulate(key$index)
  unit <- 16
  top <- 35+max(nchar(cn))*8
  limit <- max(h,top+unit*(max(counts)+1))
  column <- offset <- numeric(length(counts))
  x <- 0
  y <- top
  for(i in seq_along(counts)) {
    if(y+unit*counts[i]+6>limit) {
      x <- x+1
      y <- top
    }
    column[i] <- x
    offset[i] <- y
    y <- y+unit*counts[i]+6
  }
  cell <- 18
  stride <- 150+length(cn)*cell
  origins <- w+14+(0:max(column))*stride
  key$x <- origins[column[key$index]+1]
  key$y <- offset[key$index]+unit*(key$col-.5)
  key$label <- d$label[match(key$kegg,d$kegg)]
  keyTiles <- merge(key[c("index","kegg","col","x","y")],d,by="kegg",sort=FALSE)
  keyTiles$cx <- keyTiles$x+30+(match(keyTiles$contrast,cn)-.5)*cell
  keyTiles$cy <- -keyTiles$y
  edge <- max(origins)+stride
  pageH <- max(h,max(key$y)+unit)
  labels <- n[!duplicated(n$node),]
  indexWidth <- max(12,5+5*nchar(length(gene_sets)))
  if(any(n$width<indexWidth+4)) stop("KEGG boxes too small. Use the reaction layout.")
  n$gene <- NULL
  z <- merge(n,d,by="kegg",sort=FALSE)
  dx <- (z$width-2-indexWidth)/z$total
  dy <- (z$height-2)/length(cn)
  z$left <- z$x-z$width/2+1+indexWidth+(z$col-1)*dx
  z$right <- z$left+dx
  z$top <- -(z$y-z$height/2+1+(match(z$contrast,cn)-1)*dy)
  z$bottom <- z$top-dy
  p <- ggplot2::ggplot() +
    ggplot2::annotation_raster(img,0,w,-h,0,interpolate=FALSE) +
    ggplot2::annotate("rect",xmin=labels$x-labels$width/2+1,xmax=labels$x-labels$width/2+1+indexWidth,
      ymin=-labels$y-labels$height/2+1,ymax=-labels$y+labels$height/2-1,fill="#173F55") +
    ggplot2::annotate("text",x=labels$x-labels$width/2+1+indexWidth/2,y=-labels$y,
      label=labels$index,colour="white",size=1.99,fontface="bold") +
    panelText(origins,top-12,rep("Node",length(origins)),2.32,hjust=0,fontface="bold") +
    panelText(origins+36+length(cn)*cell,top-12,rep("Gene",length(origins)),2.32,hjust=0,fontface="bold") +
    panelText(as.vector(outer((seq_along(cn)-.5)*cell+30,origins,"+")),top-7,
      rep(cn,length(origins)),2.32,hjust=0,angle=90) +
    panelText(key$x[key$col==1]+10,key$y[key$col==1],seq_along(counts),2.34,
      colour="#173F55",fontface="bold") +
    panelText(key$x+36+length(cn)*cell,key$y,key$label,2.33,hjust=0,fontface="italic") +
    panelLine(origins[column+1],offset-3,origins[column+1]+stride-12,offset-3,"#B7C7D2",.13) +
    ggplot2::geom_tile(data=keyTiles,ggplot2::aes(x=.data$cx,y=.data$cy,fill=.data$value),
      width=cell,height=unit,colour="white",linewidth=.14) +
    ggplot2::geom_rect(data=z,ggplot2::aes(xmin=.data$left,xmax=.data$right,ymin=.data$bottom,
      ymax=.data$top,fill=.data$value),colour="white",linewidth=.065) +
    compositeFill(d$value,colour,"log2 FC") +
    ggplot2::coord_fixed(xlim=c(0,edge),ylim=c(-pageH,0),expand=FALSE) +
    ggplot2::theme_void(base_family="Helvetica") +
    ggplot2::theme(legend.position="bottom",plot.title=ggplot2::element_text(size=10,face="bold"),
      plot.subtitle=ggplot2::element_text(size=8),plot.caption=ggplot2::element_text(size=7),
      plot.margin=ggplot2::margin(5,5,5,5)) +
    ggplot2::labs(title=paste(title,map$id,sep="    /    "),
      subtitle=paste("Rows from top",paste(cn,collapse="   |   "),sep="    "),
      caption="In each box, read genes left to right in numbered key order. Grey = missing effect. Base map: KEGG / Kanehisa Laboratories.")
  ceilWidth <- ceiling((edge)*.19)
  attr(p,"key_tiles") <- keyTiles
  attr(p,"node_tiles") <- z
  attr(p,"size_mm") <- c(width=ceilWidth,height=ceiling(ceilWidth*pageH/(edge)+39))
  p
}
