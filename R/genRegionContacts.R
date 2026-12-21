regionContactInput <- function(contacts, info, assembly) {
  if (is.null(contacts) && is.null(info)) return(NULL)
  columns <- c("chr1", "start1", "end1", "chr2", "start2", "end2")
  if (!is.data.frame(contacts) || !all(columns %in% names(contacts))) {
    stop("Supply a BEDPE data frame with chr1, start1, end1, chr2, start2 and end2.", call. = FALSE)
  }
  labels <- c("assembly", "cell", "source")
  if (!is.list(info) || !all(labels %in% names(info)) || !all(vapply(info[labels], function(x) {
    is.character(x) && length(x) == 1L && !is.na(x) && nzchar(trimws(x))
  }, logical(1L)))) {
    stop("Supply assembly, cell, source and resolution_bp in 'contact_info'.", call. = FALSE)
  }
  if (!identical(info$assembly, assembly)) {
    stop("The contact assembly must match the query assembly (", assembly, ").", call. = FALSE)
  }
  resolution <- info$resolution_bp
  if (!is.numeric(resolution) || is.complex(resolution) || length(resolution) != 1L ||
      !is.finite(resolution) || resolution <= 0 || resolution != floor(resolution)) {
    stop("Supply a positive whole number in contact_info$resolution_bp.", call. = FALSE)
  }
  positions <- contacts[c("start1", "end1", "start2", "end2")]
  if (!all(vapply(positions, function(x) {
    is.numeric(x) && !is.complex(x) && is.null(dim(x)) &&
      all(is.finite(x) & x >= 0 & x == floor(x))
  }, logical(1L)))) {
    stop("BEDPE coordinates must be nonnegative whole numbers.", call. = FALSE)
  }
  chromosome <- function(x) {
    if (!is.character(x) || !is.null(dim(x)) || anyNA(x)) {
      stop("BEDPE chromosomes must be character names.", call. = FALSE)
    }
    x <- sub("^chr", "", trimws(x), ignore.case = TRUE)
    x[toupper(x) %in% c("M", "MT")] <- "M"
    if (any(!grepl("^[[:alnum:]_.]+$", x))) stop("Invalid BEDPE chromosome.", call. = FALSE)
    paste0(rep("chr", length(x)), x)
  }
  if (any(contacts$end1 <= contacts$start1 | contacts$end2 <= contacts$start2)) {
    stop("Each BEDPE end must be greater than its start.", call. = FALSE)
  }
  data <- data.frame(chr1 = chromosome(contacts$chr1), start1 = contacts$start1 + 1,
    end1 = contacts$end1, chr2 = chromosome(contacts$chr2), start2 = contacts$start2 + 1,
    end2 = contacts$end2)
  cis <- data$chr1 == data$chr2
  distinct <- data$start1 != data$start2 | data$end1 != data$end2
  info <- c(info[labels], list(resolution_bp = resolution, input_pairs = nrow(data),
                              trans_pairs = sum(!cis), self_pairs = sum(cis & !distinct)))
  list(data = data[cis & distinct, , drop = FALSE], info = info)
}

regionContactAnchors <- function(contacts, chr, left, right) {
  pairs <- contacts[contacts$chr1 == chr & contacts$start1 >= left & contacts$end1 <= right &
                      contacts$start2 >= left & contacts$end2 <= right, , drop = FALSE]
  unique(rbind(
    data.frame(tss_start = pairs$start1, tss_end = pairs$end1, start = pairs$start2, end = pairs$end2),
    data.frame(tss_start = pairs$start2, tss_end = pairs$end2, start = pairs$start1, end = pairs$end1)
  ))
}
