regHandle <- function(endpoint, action, payload) {
  handle <- curl::new_handle(connecttimeout = 10, timeout = 45)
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
    stop("The Genekitr online regulation service reached its monthly download limit.", call. = FALSE)
  }
  if (response$status_code != 200L) {
    stop("The Genekitr regulation query failed (HTTP ", response$status_code, ").", call. = FALSE)
  }
  jsonlite::fromJSON(rawToChar(response$content), simplifyVector = FALSE)
}

regRequest <- function(endpoint, action, payload = NULL) {
  regDecode(curl::curl_fetch_memory(paste0(endpoint, "/", action),
                                   regHandle(endpoint, action, payload)))
}

regFetchBatches <- function(endpoint, version, group, batches, update) {
  if (!length(batches)) return(list())
  payload <- function(keys) list(version = version, group = group, keys = as.list(keys))
  decode <- function(response, keys) {
    if (is.null(response)) return(NULL)
    if (!setequal(names(response$shards), keys)) {
      stop("The online regulation service returned an incomplete batch.", call. = FALSE)
    }
    lapply(response$shards, regReadShard)
  }
  if (length(batches) == 1L) {
    result <- decode(regRequest(endpoint, "shards", payload(batches[[1L]])), batches[[1L]])
    update(1)
    return(result)
  }
  pool <- curl::new_pool(total_con = 3L, host_con = 3L)
  handles <- lapply(batches, function(keys) regHandle(endpoint, "shards", payload(keys)))
  finished <- FALSE
  on.exit(if (!finished) invisible(lapply(handles, curl::multi_cancel)), add = TRUE)
  responses <- vector("list", length(batches))
  errors <- character(length(batches))
  completed <- 0L
  for (i in seq_along(batches)) {
    local({
      index <- i
      done <- function(response) {
        responses[[index]] <<- response
        completed <<- completed + 1L
        update(completed / length(batches))
      }
      fail <- function(message) errors[[index]] <<- message
      curl::multi_add(handles[[index]], done = done, fail = fail, pool = pool)
    })
  }
  curl::multi_run(pool = pool)
  finished <- TRUE
  if (any(nzchar(errors))) stop(errors[which(nzchar(errors))[1L]], call. = FALSE)
  if (any(vapply(responses, function(response) identical(response$status_code, 409L), logical(1L)))) {
    return(NULL)
  }
  blocks <- Map(function(response, keys) decode(regDecode(response), keys), responses, batches)
  do.call(c, unname(blocks))
}

regReadShard <- function(value) {
  connection <- gzcon(rawConnection(jsonlite::base64_dec(value)))
  on.exit(close(connection), add = TRUE)
  readRDS(connection)
}

regOnlineReference <- local({
  states <- list()

  function(endpoint, genes, cell, direction, source = "gpsadb", species = "human",
           progress = function(value) NULL) {
    if (!is.character(endpoint) || length(endpoint) != 1L || is.na(endpoint) ||
        !grepl("^(https://[^/]+|http://(127[.]0[.]0[.]1|localhost):[0-9]+)(/[^?#]*)?$", endpoint)) {
      stop("Set 'genekitr.reg_endpoint' to the Genekitr HTTPS service URL.", call. = FALSE)
    }
    endpoint <- paste0(sub("/+$", "", endpoint), "/v1/regulation",
                       if (source == "knocktf") "/knocktf" else "")
    mouse <- species == "mouse"
    if (mouse) endpoint <- paste0(endpoint, "/mouse")
    state <- states[[endpoint]]
    hash <- function(gene) substr(digest::digest(gene, algo = "xxhash32", serialize = FALSE), 1L, 2L)
    partitions <- unique(vapply(genes, hash, character(1L), USE.NAMES = FALSE))

    for (attempt in seq_len(2L)) {
      if (is.null(state) || Sys.time() >= state$expires) {
        index <- regRequest(endpoint, "manifest")
        if (!is.character(index$version) || length(index$version) != 1L ||
            !grepl("^[0-9]{4}[.][0-9]{2}[.][0-9]{2}-[0-9a-f]{12}$", index$version) ||
            !identical(index$provenance$schema, 2L)) {
          stop("The online regulation release has an invalid manifest.", call. = FALSE)
        }
        cache <- if (identical(state$index$version, index$version)) {
          state$cache
        } else list()
        state <- list(index = index, expires = Sys.time() + 300, cache = cache)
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
        blocks <- regFetchBatches(endpoint, index$version, group, batches, update)
        if (is.null(blocks)) return(NULL)
        collected <- c(collected, blocks)
        keep <- c(cache[setdiff(names(cache), keys)], collected)
        state$cache[[group]] <<- utils::tail(keep, if (group == "downstream") 96L else 128L)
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
      template <- regReference()
      if (mouse) {
        template$effects$gene_symbol <- rep(NA_character_, nrow(template$effects))
        template$experiments$regulator_symbol <- rep(NA_character_, nrow(template$experiments))
      }
      bind <- function(parts, field) dplyr::bind_rows(c(list(template[[field]][FALSE, ]),
                                                      lapply(parts, "[[", field)))
      downstream_studies <- bind(regulators, "experiments")
      selected <- downstream_studies$regulator %in% genes
      if (length(cell)) selected <- selected & regCellKey(downstream_studies$cell) %in% regCellKey(cell)
      datasets <- unique(downstream_studies$dataset[selected])
      progress(0.15)
      responses <- fetch("downstream", datasets, 4L, function(value) progress(0.15 + 0.80 * value))
      if (is.null(responses)) {
        state <- NULL
        states[[endpoint]] <<- NULL
        next
      }
      progress(1)
      recent <- c(states[setdiff(names(states), endpoint)], stats::setNames(list(state), endpoint))
      states <<- utils::tail(recent, 3L)
      return(list(provenance = c(index$provenance, list(version = index$version)),
                  effects = bind(upstream, "effects"),
                  edges = unique(bind(blocks, "edges")),
                  experiments = unique(bind(blocks, "experiments")),
                  trrust = unique(dplyr::bind_rows(lapply(blocks, "[[", "trrust"))),
                  downstream = dplyr::bind_rows(c(list(template$effects[FALSE, ]), responses))))
    }
    stop("The online regulation release changed during the query. Try again.", call. = FALSE)
  }
})
