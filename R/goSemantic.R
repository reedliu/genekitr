# Read the local Bioconductor SQLite snapshots without loading an OrgDb object.
# Cache only ontology indices and information content, never query results.
.goIndex <- new.env(parent = emptyenv())

goSnapshot <- function(pkg) {
  if (!requireNamespace("DBI", quietly=TRUE) || !requireNamespace("RSQLite", quietly=TRUE))
    stop("Install DBI and RSQLite for GO similarity.")
  f <- system.file("extdata", sub("[.]db$", ".sqlite",pkg), package=pkg)
  if (!nzchar(f)) stop("Missing GO annotation. Install with BiocManager::install('",pkg,"').")
  info <- file.info(f)
  list(file=f, version=as.character(utils::packageVersion(pkg)),
       key=paste(f,info$size,as.numeric(info$mtime)))
}

goRead <- function(src,query) {
  con <- DBI::dbConnect(RSQLite::SQLite(),src$file,flags=RSQLite::SQLITE_RO)
  on.exit(DBI::dbDisconnect(con))
  DBI::dbGetQuery(con,query)
}

goTerms <- function() {
  src <- goSnapshot("GO.db")
  if (!identical(.goIndex$source$key,src$key)) {
    terms <- goRead(src,"SELECT _id AS idx, go_id, term, ontology FROM go_term")
    rm(list=ls(.goIndex,all.names=TRUE),envir=.goIndex)
    .goIndex$terms <- terms
    .goIndex$source <- src
  }
  .goIndex$terms
}

goGraph <- function(ont) {
  stopifnot(length(ont)==1L,ont %in% c("BP","CC","MF"))
  if (!is.null(.goIndex[[ont]])) return(.goIndex[[ont]])
  tt <- .goIndex$terms
  tt <- tt[tt$ontology==ont,]
  tab <- paste0("go_",tolower(ont))
  # Stored transitive closure contains each relationship once, even in a DAG.
  edges <- goRead(.goIndex$source,paste("SELECT _id, _offspring_id FROM",paste0(tab,"_offspring")))
  a <- match(edges[[1]],tt$idx)
  b <- match(edges[[2]],tt$idx)
  keep <- !is.na(a) & !is.na(b)
  a <- a[keep]
  b <- b[keep]
  parent <- goRead(.goIndex$source,paste("SELECT _id, _parent_id, relationship_type FROM",paste0(tab,"_parents")))
  u <- match(parent[[1]],tt$idx)
  v <- match(parent[[2]],tt$idx)
  ok <- !is.na(u) & !is.na(v)
  links <- data.frame(child=u[ok],parent=v[ok],type=parent[[3]][ok])
  links$w <- ifelse(links$type=="isa",.8,ifelse(links$type=="part of",.6,.7))
  idx <- seq_len(nrow(tt))
  g <- list(id=tt$go_id,term=tt$term,ont=ont,links=links,
            anc=unname(split(c(idx,a),factor(c(idx,b),levels=idx))),
            parent=unname(split(seq_len(nrow(links)),factor(links$child,levels=idx))),
            from=a,to=b)
  .goIndex[[ont]] <- g
  g
}

goOrg <- function(org,x) {
  if (is.null(org)) org <- attr(x,"go_organism",exact=TRUE)
  if (is.null(org)) org <- attr(x,"enrichment_provenance",exact=TRUE)$organism
  if (is.null(org) && grepl("^[A-Za-z]+_(BP|MF|CC)_",names(x)[1],ignore.case=TRUE))
    org <- sub("_.*","",names(x)[1])
  if (length(org)!=1L || is.na(org) || !nzchar(org))
    stop("Supply org, e.g. org = 'human' or 'mouse', or use sim_method = 'Wang'.")
  org <- tolower(org)
  code <- switch(org,human="hs",hsapiens="hs",hsa="hs",mouse="mm",mmusculus="mm",
                 rat="rn",rnorvegicus="rn",org)
  if (nchar(code)>2) {
    sp <- ensOrg_name_data()
    key <- match(code,tolower(sp$latin_short_name))
    code <- if(!is.na(key) && !is.na(sp$bioc_name[key])) tolower(sp$bioc_name[key]) else
      tolower(mapBiocOrg(org))
  }
  if(!grepl("^[a-z]{2}$",code)) stop("Unknown organism.")
  switch(code,at="org.At.tair.db",sc="org.Sc.sgd.db",
         paste0("org.",stringr::str_to_title(code),".eg.db"))
}

goIC <- function(g,pkg) {
  src <- goSnapshot(pkg)
  key <- paste(pkg,g$ont)
  if (identical(.goIndex[[key]]$key,src$key)) return(.goIndex[[key]])
  counts <- goRead(src,paste0("SELECT go_id, count(*) AS n FROM go_",tolower(g$ont)," GROUP BY go_id"))
  if(!nrow(counts)) stop("No annotations for this ontology.")
  direct <- counts$n[match(g$id,counts$go_id)]
  direct[is.na(direct)] <- 0
  total <- direct
  extra <- rowsum(direct[g$to],g$from,reorder=FALSE)
  i <- as.integer(rownames(extra))
  total[i] <- total[i]+extra[,1L]
  ic <- -log(total/sum(counts$n))
  ans <- list(key=src$key,version=src$version,ic=ic,scale=max(c(0,ic[is.finite(ic)])))
  .goIndex[[key]] <- ans
  ans
}

# The highest weighted path from a term to each ancestor determines its
# contribution. Only visit the ancestors of the requested nodes.
goWang <- function(g,idx) {
  nodes <- unique(unlist(g$anc[idx],use.names=FALSE))
  address <- integer(length(g$id))
  address[nodes] <- seq_along(nodes)
  links <- g$links
  val <- lapply(idx,function(i) {
    s <- numeric(length(nodes))
    s[address[i]] <- 1
    front <- i
    while(length(front)) {
      j <- unlist(g$parent[front],use.names=FALSE)
      if (!length(j)) break
      z <- s[address[links$child[j]]]*links$w[j]
      k <- links$parent[j]
      ord <- order(z,decreasing=TRUE)
      win <- ord[!duplicated(k[ord])]
      win <- win[z[win]>s[address[k[win]]]]
      front <- k[win]
      s[address[front]] <- z[win]
    }
    s[address[g$anc[[i]]]]
  })
  w <- Matrix::sparseMatrix(i=rep(seq_along(idx),lengths(val)),
       j=address[unlist(g$anc[idx],use.names=FALSE)],x=unlist(val,use.names=FALSE))
  num <- as.matrix(Matrix::tcrossprod(w,w>0))
  (num+t(num))/outer(Matrix::rowSums(w),Matrix::rowSums(w),"+")
}

goSimilarity <- function(g,idx,method,info=NULL) {
  if(method=="Wang") {
    m <- goWang(g,idx)
  } else {
    # Overwrite each shared ancestor block in increasing IC order. The final
    # value is the most informative common ancestor for every pair.
    a <- g$anc[idx]
    groups <- split(rep(seq_along(idx),lengths(a)),unlist(a,use.names=FALSE))
    weight <- info$ic[as.integer(names(groups))]
    # Normalization and rounding commute with maximum over shared ancestors.
    if (method == "Resnik") weight <- round(weight / info$scale, 3)
    m <- matrix(0,length(idx),length(idx))
    for(j in order(weight)) {
      k <- groups[[j]]
      m[k,k] <- weight[j]
    }
    if (method != "Resnik") {
      denom <- outer(info$ic[idx],info$ic[idx],"+")
      if (method=="Jiang") {
        m <- 1-(denom-2*m)/info$scale
        m[m<0] <- 0
      } else {
        lin <- 2*m/denom
        lin[denom==0] <- 1
        m <- if(method=="Rel") lin*(-expm1(-m)) else lin
      }
    }
  }
  dimnames(m) <- list(g$id[idx],g$id[idx])
  if (method == "Resnik") m else round(m,3)
}

# Complete linkage cannot join disconnected components at the cut. Build a
# spanning star per qualifying ancestor instead of enumerating all its pairs.
# The distance comparison is exactly the one used by cutree, including ties.
goResnikBlocks <- function(g, idx, info, threshold) {
  n <- length(idx)
  a <- g$anc[idx]
  ancestors <- unlist(a, use.names = FALSE)
  qualifies <- 1 - round(info$ic / info$scale, 3) <= 1 - threshold
  keep <- qualifies[ancestors]
  terms <- rep.int(seq_len(n), lengths(a))[keep]
  ids <- ancestors[keep]
  first <- terms[match(ids, ids)]
  use <- first != terms
  if (!any(use)) return(list())
  graph <- igraph::make_empty_graph(n, directed = FALSE)
  graph <- igraph::add_edges(graph, as.vector(rbind(terms[use], first[use])))
  component <- igraph::components(graph)
  blocks <- split(seq_len(n), component$membership)
  blocks[lengths(blocks) > 1L]
}

# Build the lower triangle column by column. Avoid the extra square
# distance matrix and row/column masks allocated by as.dist(1 - m).
goDistances <- function(m) {
  n <- nrow(m)
  d <- numeric(n * (n - 1) / 2)
  start <- 0
  for (i in seq_len(n - 1L)) {
    end <- start + n - i
    d[(start + 1):end] <- 1 - m[(i + 1L):n, i]
    start <- end
  }
  structure(d, Size = n, Diag = FALSE, Upper = FALSE, class = "dist")
}

goReduce <- function(m,score,threshold) {
  n <- nrow(m)
  cl <- if(n==1L) 1L else stats::cutree(stats::hclust(goDistances(m),method="complete"),h=1-threshold)
  # Ties prefer the more distinctive term within its cluster.
  groups <- split(seq_len(n),cl)
  best <- vapply(groups,function(i) {
    tied <- i[score[i]==max(score[i])]
    if(length(tied)==1L) return(tied)
    similarity <- rowSums(m[tied,i,drop=FALSE])-m[cbind(tied,tied)]
    tied[order(similarity,-tied)[1L]]
  },integer(1))
  unname(best[as.character(cl)])
}

goInput <- function(x,ont) {
  if(!is.data.frame(x) || !ncol(x)) stop("Supply a GO enrichment table.")
  id <- as.character(if("ID" %in% names(x)) x[["ID"]] else x[[1L]])
  if(anyNA(id) || any(!grepl("^GO:[0-9]{7}$",id)))
    stop("Expected GO identifiers such as GO:0008150 in ID or the first column.")
  tt <- goTerms()
  known <- tt$ontology[match(id,tt$go_id)]
  if(is.null(ont)) {
    saved <- attr(x,"go_ontology",exact=TRUE)
    if(length(saved)==1L && toupper(saved) %in% c("BP","MF","CC")) ont <- saved
  }
  if(!is.null(ont)) {
    ont <- toupper(ont)
    if (length(ont)!=1L || !ont %in% c("BP","MF","CC")) stop("Use BP, MF or CC.")
    if (any(known!=ont,na.rm=TRUE)) stop("GO IDs disagree with the requested ontology.")
  }
  list(id=id,ont=known)
}

goScores <- function(x) {
  p <- x[["qvalue"]]
  if(is.null(p)) p <- rep(NA_real_,nrow(x))
  if (!is.null(x[["p.adjust"]])) p[is.na(p)] <- x[["p.adjust"]][is.na(p)]
  if(!is.numeric(p) || any(!is.finite(p) | p<0 | p>1))
    stop("Supply qvalue or p.adjust between 0 and 1 for each term.")
  -log10(pmax(.Machine$double.xmin,p))
}

goBlock <- function(ids,score,ont,method,pkg,threshold,plot=FALSE) {
  g <- goGraph(ont)
  idx <- match(ids,g$id)
  info <- if(method!="Wang") goIC(g,pkg)
  ok <- if(is.null(info)) rep(TRUE,length(idx)) else is.finite(info$ic[idx]) & info$scale>0
  parent <- seq_along(ids)
  sim <- rep(NA_real_,length(idx))
  m <- NULL
  if(any(ok)) {
    i <- which(ok)
    if (!plot && method == "Resnik" && length(i) >= 1000L && threshold > 0) {
      sim[i] <- round(info$ic[idx[i]] / info$scale, 3)
      blocks <- goResnikBlocks(g, idx[i], info, threshold)
      for (block in blocks) {
        j <- i[block]
        part <- goSimilarity(g, idx[j], method, info)
        selected <- goReduce(part, score[j], threshold)
        parent[j] <- j[selected]
        sim[j] <- part[cbind(seq_along(j), selected)]
      }
    } else {
      m <- goSimilarity(g,idx[i],method,info)
      selected <- goReduce(m,score[i],threshold)
      parent[i] <- i[selected]
      sim[i] <- m[cbind(seq_along(i),selected)]
    }
  }
  r <- data.frame(go=ids,parent=ids[parent],similarity=sim,score=score,
                  status=ifelse(!ok,"no_information",ifelse(ids==ids[parent],"kept","merged")))
  if(plot) {
    if (!all(ok)) stop("Some terms lack annotation counts. Try sim_method = 'Wang'.")
    r$term <- g$term[idx]
    r$parentTerm <- r$term[parent]
  }
  list(r=r,m=if(plot) m,version=info$version)
}

get_sim_data <- function(enrich_df,org=NULL,ont=NULL,sim_method) {
  z <- goInput(enrich_df,ont)
  if(anyNA(z$ont) || length(unique(z$ont))!=1L || anyDuplicated(z$id))
    stop("For a GO plot, supply unique current IDs from one ontology and group.")
  pkg <- if(sim_method!="Wang") goOrg(org,enrich_df)
  goBlock(z$id,goScores(enrich_df),z$ont[1],sim_method,pkg,.3,TRUE)
}

goMapData <- function(enrich_df,ont=NULL) {
  z <- goInput(enrich_df,ont)
  if(anyNA(z$ont) || length(unique(z$ont))!=1L)
    stop("For a GO map, supply current IDs from one ontology.")
  g <- goGraph(z$ont[1])
  id <- match(z$id,g$id)
  a <- g$anc[id]
  wanted <- union(id,setdiff(unique(unlist(a)),Reduce(intersect,a)))
  e <- g$links[g$links$child %in% wanted,,drop=FALSE]
  edge <- data.frame(parent=g$id[e$parent],go_id=g$id[e$child],relationship=e$type)
  u <- unique(c(id,e$parent,e$child))
  list(edge=edge,node=data.frame(go_id=g$id[u],Term=g$term[u],Ontology=g$ont))
}
