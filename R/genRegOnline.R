regHandle <- function(endpoint, action, payload, attempt) {
  handle <- curl::new_handle(connecttimeout = c(10, 15, 20)[attempt], timeout = 45)
  curl::handle_setopt(handle, url = paste0(endpoint, "/", action))
  if (!is.null(payload)) {
    curl::handle_setheaders(handle, "Content-Type" = "application/json")
    curl::handle_setopt(handle, postfields = jsonlite::toJSON(payload, auto_unbox = TRUE))
  }
  handle
}

regDecode <- function(response) {
  if (response$status_code == 409L) return(NULL)
  if (response$status_code == 429L) {
    limit <- tryCatch(jsonlite::fromJSON(rawToChar(response$content))$error, error = function(e) NULL)
    if (identical(limit, "monthly_download_limit")) {
      stop("The Genekitr online regulation service reached its monthly download limit. ",
           "Run the same genReg() query after the quota resets.", call. = FALSE)
    }
    stop("The Genekitr online regulation service returned HTTP 429. Retry later.", call. = FALSE)
  }
  if (response$status_code != 200L) {
    stop("The Genekitr regulation query failed (HTTP ", response$status_code, ").", call. = FALSE)
  }
  jsonlite::fromJSON(rawToChar(response$content), simplifyVector = FALSE)
}

regSendWave <- function(endpoint, action, payloads, attempt, pool) {
  handles <- lapply(payloads, function(payload) regHandle(endpoint, action, payload, attempt))
  on.exit(if (length(handles)) invisible(lapply(handles, curl::multi_cancel)))
  replies <- vector("list", length(handles))
  for (i in seq_along(handles)) {
    local({
      index <- i
      curl::multi_add(handles[[index]],
        done = function(response) replies[[index]] <<- list(response = response),
        fail = function(message) replies[[index]] <<- list(error = message),
        pool = pool)
    })
  }
  curl::multi_run(pool = pool)
  handles <- list()
  replies
}

regTransfer <- function(endpoint, action, payloads, accept, on_retry, label, pool,
                        allow_missing = FALSE) {
  indices <- seq_along(payloads)
  for (wave in split(indices, ceiling(indices / 3L))) {
    pending <- wave
    for (attempt in seq_len(3L)) {
      if (attempt > 1L) {
        on_retry()
        Sys.sleep(c(0.4, 1)[attempt - 1L])
      }
      replies <- regSendWave(endpoint, action, payloads[pending], attempt, pool)
      status <- vapply(replies, function(reply) {
        if (is.null(reply$response)) NA_integer_ else as.integer(reply$response$status_code)
      }, integer(1L))
      if (any(status == 409L, na.rm = TRUE)) return(FALSE)
      if (allow_missing && identical(status, 404L)) return(FALSE)
      retry <- is.na(status) | status %in% c(408L, 500L, 502L, 503L, 504L)
      for (i in which(!retry & status == 200L)) {
        accept(pending[i], regDecode(replies[[i]]$response))
      }
      rejected <- which(!retry & status != 200L)
      if (length(rejected)) regDecode(replies[[rejected[1L]]]$response)
      if (!any(retry)) break
      if (attempt == 3L) {
        failed <- which(retry)[1L]
        reason <- if (is.na(status[failed])) replies[[failed]]$error else paste("HTTP", status[failed])
        stop("Could not load ", label, " from the Genekitr service after 3 attempts (",
             reason, "). Run the same query again to resume.", call. = FALSE)
      }
      pending <- pending[retry]
    }
  }
  TRUE
}

regReadShard <- function(value) {
  connection <- gzcon(rawConnection(jsonlite::base64_dec(value)))
  on.exit(close(connection), add = TRUE)
  readRDS(connection)
}

regOnlineReference <- local({
  states <- list()

  function(endpoint, genes, cell, direction, source = "gpsadb", species = "human",
           progress = function(value) NULL, on_retry = function() NULL, catalogue = FALSE) {
    if (!is.character(endpoint) || length(endpoint) != 1L || is.na(endpoint) ||
        !grepl("^(https://[^/]+|http://(127[.]0[.]0[.]1|localhost):[0-9]+)(/[^?#]*)?$", endpoint)) {
      stop("Set 'genekitr.reg_endpoint' to the Genekitr HTTPS service URL.", call. = FALSE)
    }
    endpoint <- paste0(sub("/+$", "", endpoint), "/v1/regulation",
                       if (source == "knocktf") "/knocktf" else "")
    mouse <- species == "mouse"
    if (mouse) endpoint <- paste0(endpoint, "/mouse")
    state <- states[[endpoint]]
    pool <- curl::new_pool(total_con = 3L, host_con = 3L)
    save_state <- function() {
      recent <- c(states[setdiff(names(states), endpoint)], stats::setNames(list(state), endpoint))
      states <<- utils::tail(recent, 3L)
    }
    hash <- function(gene) substr(digest::digest(gene, algo = "xxhash32", serialize = FALSE), 1L, 2L)
    partitions <- unique(vapply(genes, hash, character(1L), USE.NAMES = FALSE))

    for (attempt in seq_len(2L)) {
      if (is.null(state) || Sys.time() >= state$expires) {
        index <- NULL
        regTransfer(endpoint, "manifest", list(NULL), function(i, response) index <<- response,
                    on_retry, paste(source, "release information"), pool)
        if (!is.character(index$version) || length(index$version) != 1L ||
            !grepl("^[0-9]{4}[.][0-9]{2}[.][0-9]{2}-[0-9a-f]{12}$", index$version) ||
            !identical(index$provenance$schema, 2L)) {
          stop("The online regulation release has an invalid manifest.", call. = FALSE)
        }
        cache <- if (identical(state$index$version, index$version)) {
          state$cache
        } else list()
        state <- list(index = index, expires = Sys.time() + 300, cache = cache)
        save_state()
      }
      index <- state$index
      if (mouse && length(cell) && identical(index$provenance$metadata_experiments, 0L)) {
        stop("Biosample names are unavailable in this mouse KnockTF release. Omit 'cell'.", call. = FALSE)
      }

      fetch <- function(group, keys, batch_size, update = function(value) NULL) {
        cache <- state$cache[[group]]
        collected <- cache[intersect(keys, names(cache))]
        pending <- setdiff(keys, names(collected))
        batches <- split(pending, ceiling(seq_along(pending) / batch_size))
        payloads <- lapply(batches, function(batch) {
          list(version = index$version, group = group, keys = as.list(batch))
        })
        completed <- 0L
        accept <- function(i, response) {
          if (!setequal(names(response$shards), batches[[i]])) {
            stop("The online regulation service returned an incomplete batch.", call. = FALSE)
          }
          blocks <- lapply(response$shards, regReadShard)
          collected <<- c(collected, blocks)
          keep <- c(cache[setdiff(names(cache), keys)], collected)
          state$cache[[group]] <<- utils::tail(keep, if (group == "downstream") 96L else 128L)
          save_state()
          completed <<- completed + 1L
          update(completed / length(batches))
        }
        if (!regTransfer(endpoint, "shards", payloads, accept, on_retry, paste(source, group), pool)) {
          return(NULL)
        }
        as.list(collected[keys])
      }

      upstream <- if (direction == "downstream") list() else
        fetch("upstream", intersect(partitions, unlist(index$upstream)), if (mouse) 8L else 32L)
      regulators <- if (direction == "upstream") list() else
        fetch("downstream-index", intersect(partitions, unlist(index[["downstream-index"]])), 32L)
      if (is.null(upstream) || is.null(regulators)) {
        state <- NULL
        states[[endpoint]] <<- NULL
        next
      }

      blocks <- c(upstream, regulators)
      template <- regShardSchema(mouse)
      bind <- function(parts, field) dplyr::bind_rows(c(list(template[[field]]),
                                                      lapply(parts, "[[", field)))
      downstream_studies <- bind(regulators, "experiments")
      selected <- downstream_studies$regulator %in% genes
      if (catalogue) return(unique(downstream_studies[selected, , drop = FALSE]))
      if (length(cell)) {
        labels <- biosampleKey(downstream_studies$cell)
        # Fetch candidates here. The caller resolves the name across its sources.
        keys <- biosampleKey(cell)
        matches <- labels %in% keys
        for (key in unique(keys[nchar(keys) >= 3L])) {
          matches <- matches | grepl(key, labels, fixed = TRUE)
        }
        selected <- selected & matches
      }
      datasets <- unique(downstream_studies$dataset[selected])
      progress(0.15)
      responses <- fetch("downstream", datasets, 4L, function(value) progress(0.15 + 0.80 * value))
      if (is.null(responses)) {
        state <- NULL
        states[[endpoint]] <<- NULL
        next
      }
      progress(1)
      return(list(provenance = c(index$provenance, list(version = index$version)),
                  effects = bind(upstream, "effects"),
                  edges = unique(bind(blocks, "edges")),
                  experiments = unique(bind(blocks, "experiments")),
                  trrust = unique(dplyr::bind_rows(lapply(blocks, "[[", "trrust"))),
                  downstream = dplyr::bind_rows(c(list(template$effects), responses))))
    }
    stop("The online regulation release changed during the query. Try again.", call. = FALSE)
  }
})

# Keep empty query results typed even when the service returns no shards.
regShardSchema <- function(mouse) {
  schema <- list(
    edges = data.frame(gene = character(), regulator = character(), collectri = character()),
    effects = data.frame(gene = character(), dataset = character(),
                         log2fc = double(), padj = double()),
    experiments = data.frame(dataset = character(), regulator = character(),
      regulator_ensembl = character(), cell = character(), tissue = character(),
      method = character(), perturbation = character(), n_samples = integer(),
      accession = character(), accession_url = character(), source = character(),
      n_control = integer(), n_treated = integer(), status = character())
  )
  if (mouse) {
    schema$effects$gene_symbol <- character()
    schema$experiments$regulator_symbol <- character()
  }
  schema
}

regBiosamples <- function(id, org) {
  if (!is.character(id) || !length(id) || anyNA(id) ||
      any(!grepl("^[A-Z0-9][A-Z0-9._-]{0,59}$", toupper(trimws(id))))) {
    stop("Supply a regulator symbol in 'id' to list its perturbation biosamples.", call. = FALSE)
  }
  genes <- unique(toupper(trimws(id)))
  if (!is.null(getOption("genekitr.reg_reference"))) {
    ref <- regReference()
    if (!identical(ref$provenance$species %||% "human", org)) {
      stop("The reference does not match the selected species.", call. = FALSE)
    }
    studies <- ref$experiments[ref$experiments$regulator %in% genes, , drop = FALSE]
  } else {
    endpoint <- getOption("genekitr.reg_endpoint", "https://genekitgulation-lhqgnjsyas.cn-shenzhen.fcapp.run")
    sources <- if (org == "mouse") "knocktf" else c("gpsadb", "knocktf")
    studies <- dplyr::bind_rows(lapply(sources, function(source) {
      regOnlineReference(endpoint, genes, NULL, "downstream", source, org, catalogue = TRUE)
    }))
  }
  studies$cell[studies$status %in% "modeled"]
}

regReverseReference <- local({
  states <- list()

  function(endpoint, genes, versions, on_retry, progress) {
    endpoint <- paste0(sub("/+$", "", endpoint), "/v1/regulation/reverse")
    state <- states[[endpoint]]
    pool <- curl::new_pool(total_con = 3L, host_con = 3L)
    save_state <- function() {
      recent <- c(states[setdiff(names(states), endpoint)], stats::setNames(list(state), endpoint))
      states <<- utils::tail(recent, 3L)
    }
    for (attempt in seq_len(2L)) {
      if (is.null(state) || Sys.time() >= state$expires) {
        index <- NULL
        available <- regTransfer(endpoint, "manifest", list(NULL),
          function(i, response) index <<- response, on_retry, "expanded upstream release", pool,
          allow_missing = TRUE)
        if (!available) return(NULL)
        if (!identical(index$schema, 1L) || !is.character(index$version) ||
            length(index$version) != 1L ||
            !grepl("^[0-9]{4}[.][0-9]{2}[.][0-9]{2}-[0-9a-f]{12}$", index$version)) {
          stop("The expanded upstream release has an invalid manifest.", call. = FALSE)
        }
        if (!identical(state$index$version, index$version)) state <- list()
        state$index <- index
        state$expires <- Sys.time() + 300
        save_state()
      }
      if (!identical(state$index$sources[names(versions)], versions)) {
        message("Expanded upstream data are unavailable for the current source versions.")
        return(NULL)
      }
      collected <- state$cache[intersect(genes, names(state$cache))]
      pending <- setdiff(genes, names(collected))
      batches <- split(pending, ceiling(seq_along(pending) / 12L))
      payloads <- lapply(seq_along(batches), function(i) {
        list(version = state$index$version, genes = as.list(batches[[i]]),
             metadata = i == 1L && is.null(state$experiments))
      })
      complete <- 0L
      accept <- function(i, response) {
        if (!setequal(names(response$records), batches[[i]]) ||
            (payloads[[i]]$metadata && is.null(response$experiments))) {
          stop("The online regulation service returned an incomplete upstream batch.", call. = FALSE)
        }
        if (!is.null(response$experiments)) state$experiments <<- regReadShard(response$experiments)
        blocks <- lapply(response$records, function(value) {
          if (!is.null(value)) {
            unserialize(memDecompress(jsonlite::base64_dec(value), type = "gzip"))
          }
        })
        collected <<- c(collected, blocks)
        state$cache <<- utils::tail(c(state$cache[setdiff(names(state$cache), genes)], collected), 128L)
        save_state()
        complete <<- complete + 1L
        progress(complete / length(batches))
      }
      if (regTransfer(endpoint, "records", payloads, accept, on_retry,
                      "expanded upstream data", pool)) {
        studies <- state$experiments
        parts <- lapply(genes, function(gene) {
          rows <- collected[[gene]]
          if (is.null(rows)) return(NULL)
          data.frame(gene = gene, dataset = studies$dataset[rows$experiment],
                     log2fc = rows$log2fc, padj = rows$padj)
        })
        progress(1)
        empty <- data.frame(gene = character(), dataset = character(), log2fc = numeric(),
                            padj = numeric())
        return(list(version = state$index$version, sources = state$index$sources,
                    experiments = studies, effects = dplyr::bind_rows(c(list(empty), parts))))
      }
      state <- NULL
      states[[endpoint]] <<- NULL
    }
    stop("The expanded upstream release changed during the query. Try again.", call. = FALSE)
  }
})
