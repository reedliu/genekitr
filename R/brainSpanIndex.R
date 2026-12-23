brainSpanPublicIndex <- function() {
  paste0("https://genekitr-china.oss-accelerate.aliyuncs.com/",
         "info/gene/v2/staging/brainspan/releases/",
         "8506dc9661ea41f0cc9465e388eae7d9c368312e04433d332fc9033719765a27")
}

exprBrainSpanIndex <- function(ids, path) {
  remote <- brainSpanIndexURL(path)
  root <- if (remote) brainSpanIndexCache(path) else path
  if (remote) brainSpanFetch(path, root, "catalog.rds", basename(path))
  catalog <- readRDS(file.path(root, "catalog.rds"))
  shards <- catalog$shards
  if (!identical(catalog$schema, 1L) ||
      !identical(catalog$source_sha256, "c0e7293bcffde300272b56643ac17706268f4d4617eb5975f3fe8e2dd38b3b66") ||
      !NROW(shards) || !identical(shards$first, c(1L, utils::head(shards$last, -1L) + 1L)) ||
      any(shards$last < shards$first) || utils::tail(shards$last, 1L) != nrow(catalog$genes) ||
      !all(grepl("^rows-[0-9]+[.]rds$", shards$file))) {
    stop("The BrainSpan index does not match the supported release.", call. = FALSE)
  }
  genes <- catalog$genes
  hits <- exprMatches(ids, genes$ensembl_gene_id, genes$gene_symbol, genes$entrez_id)
  if (remote) {
    selected <- genes$row_num[unique(unlist(hits, use.names = FALSE))]
    if (!length(selected)) return(NULL)
    needed <- unique(findInterval(selected, shards$first))
    missing_shards <- !file.exists(file.path(root, shards$file[needed]))
    if (sum(missing_shards) > getOption("genekitr.brainspan_index_max_requests", 256L)) {
      return(exprBrainSpanArchive(ids))
    }
    brainSpanFetch(path, root, shards$file[needed], shards$sha256[needed])
  }
  exprBrainSpanSummary(ids, genes, catalog$samples, function(selected) {
    shard <- findInterval(selected, shards$first)
    needed <- unique(shard)
    values <- vector("list", length(selected))
    for (i in needed) {
      file <- file.path(root, shards$file[i])
      if (!remote && !brainSpanIndexVerified(file, shards$sha256[i])) {
        stop("The BrainSpan index shard failed checksum verification.", call. = FALSE)
      }
      lines <- readRDS(file)
      if (length(lines) != shards$last[i] - shards$first[i] + 1L) {
        stop("The BrainSpan index shard has incomplete gene rows.", call. = FALSE)
      }
      take <- which(shard == i)
      rows <- lines[selected[take] - shards$first[i] + 1L]
      values[take] <- lapply(strsplit(rows, ",", fixed = TRUE), as.numeric)
    }
    if (any(lengths(values) != nrow(catalog$samples))) {
      stop("The BrainSpan index has incomplete sample values.", call. = FALSE)
    }
    stats::setNames(values, selected)
  }, hits = hits)
}

brainSpanIndexURL <- function(path) {
  grepl("^https://|^http://127[.]0[.]0[.]1:[0-9]+/", path)
}

brainSpanIndexVerified <- function(file, sha256) {
  file.exists(file) && identical(digest::digest(file, file = TRUE, algo = "sha256"), sha256)
}

brainSpanIndexCache <- function(url) {
  checksum <- basename(url)
  if (!grepl("^[0-9a-f]{64}$", checksum)) {
    stop("The BrainSpan index URL must end in the SHA-256 of its catalog.", call. = FALSE)
  }
  file.path(tools::R_user_dir("genekitr", "cache"), "expression", "brainspan", checksum)
}

brainSpanFetch <- function(url, root, names, checksums) {
  tryProjectOssRoutes(url, function(route) brainSpanFetchFrom(route, root, names, checksums))
}

brainSpanFetchFrom <- function(url, root, names, checksums) {
  targets <- file.path(root, names)
  pending <- which(!mapply(brainSpanIndexVerified, targets, checksums, USE.NAMES = FALSE))
  if (!length(pending)) return(invisible(NULL))
  dir.create(root, recursive = TRUE, showWarnings = FALSE)

  pool <- curl::new_pool(total_con = 8L, host_con = 8L)
  on.exit(invisible(lapply(curl::multi_list(pool), curl::multi_cancel)))
  problems <- vector("character", length(names))
  download <- function(i) {
    problems[i] <<- "download did not complete"
    curl::curl_fetch_multi(paste(url, names[i], sep = "/"), pool = pool,
      handle = curl::new_handle(connecttimeout = 5L, timeout = 15L),
      fail = function(reason) problems[i] <<- reason,
      done = function(response) {
        if (response$status_code != 200L) {
          problems[i] <<- paste("HTTP", response$status_code)
          return(invisible(NULL))
        }
        path <- tempfile(tmpdir = root)
        on.exit(unlink(path))
        writeBin(response$content, path)
        if (brainSpanIndexVerified(path, checksums[i]) &&
            (file.rename(path, targets[i]) || brainSpanIndexVerified(targets[i], checksums[i]))) {
          problems[i] <<- ""
        } else {
          problems[i] <<- "checksum or cache write failed"
        }
      })
  }
  invisible(lapply(pending, download))
  curl::multi_run(pool = pool)
  failed <- which(nzchar(problems))
  if (length(failed)) {
    i <- failed[1L]
    stop("BrainSpan index ", names[i], ": ", problems[i], ".", call. = FALSE)
  }
  invisible(NULL)
}
