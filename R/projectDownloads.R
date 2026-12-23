# Both names access the same published bucket. Preserve caller-specified URLs.
projectOssRoutes <- function(url) {
  regional <- "https://genekitr-china.oss-cn-shenzhen.aliyuncs.com"
  origins <- c(web.url, regional)
  from <- which(startsWith(url, paste0(origins, "/")))
  if (!length(from)) return(url)
  c(url, paste0(origins[-from], substring(url, nchar(origins[from]) + 1L)))
}

tryProjectOssRoutes <- function(url, request) {
  for (route in projectOssRoutes(url)) {
    result <- tryCatch(request(route), error = identity)
    if (!inherits(result, "error")) return(result)
  }
  stop(result)
}

verifiedReferenceDownload <- function(urls, path, valid, timeout) {
  for (url in urls) {
    unlink(path)
    handle <- curl::new_handle(connecttimeout = 4L, timeout = timeout,
                               low_speed_limit = 16384L, low_speed_time = 8L,
                               httpheader = c(Accept = "application/vnd.github.raw+json"))
    status <- tryCatch(curl::curl_fetch_disk(url, path, handle)$status_code,
                       error = function(e) NA_integer_)
    if (isTRUE(status == 200L) && valid(path)) return(TRUE)
  }
  FALSE
}
