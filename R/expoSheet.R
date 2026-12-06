#' Write multiple tables to an Excel workbook
#'
#' Save named tables as separate worksheets for sharing or review.
#' @param data_list A result from \code{genContext()}, a data frame, or a list
#'   of tables. Named lists may omit \code{data_name}.
#' @param data_name Optional worksheet names. Supply them to choose the names
#'   of individual tables.
#' @param filename A character string naming an xlsx file.
#' @param dir Output directory. Automatic exports default to the working
#'   directory. Exports with explicit worksheet names default to \code{tempdir()}.
#' @param overwrite If TRUE, overwrite any existing file.
#' @importFrom rlang .data
#' @importFrom openxlsx createWorkbook addWorksheet writeData createStyle addStyle setColWidths
#'   saveWorkbook
#'
#' @return Writes an XLSX file and invisibly returns its path. A gene context
#'   workbook includes evidence, ID mappings, available details and sources.
#'   The \code{run_settings} sheet records atlas and query filters when set.
#'   \code{source_details} records the analysis software when known and the
#'   Genekitr version used to export the workbook.
#'   For a \code{genGSEA()} result, the
#'   worksheet contains \code{gsea_df}. When enrichment provenance is available, a
#'   separate worksheet records the analysis settings.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#exportxlsx}{Online function guide}
#' @export
#' @examples
#' exportXlsx(list(mtcars, ToothGrowth), c("Cars", "Teeth"),
#'           filename = "tables.xlsx", dir = tempdir())
exportXlsx <- function(data_list,
                      data_name = NULL,
                      filename = NULL,
                      dir = tempdir(),
                      overwrite = TRUE) {

  if (is.null(data_name)) {
    if (missing(dir)) dir <- if (is.null(filename)) getwd() else dirname(filename)
    if (!is.null(filename)) filename <- basename(filename)
    old_context <- is.list(data_list) && !is.data.frame(data_list) &&
      is.character(data_list$gene_id) && length(data_list$gene_id) == 1L &&
      any(c("evidence", "coverage", "atlas", "literature") %in% names(data_list))
    if (inherits(data_list, "genekitr_context") || old_context) {
      data_list <- contextWorkbook(data_list)
    }
    if (is.data.frame(data_list)) data_list <- list(results = data_list)
    if (!is.list(data_list) || !length(data_list) ||
        !all(vapply(data_list, is.data.frame, logical(1L)))) {
      stop("Supply a data frame, tables, or a genContext() result.", call. = FALSE)
    }
    data_name <- names(data_list) %||% rep("", length(data_list))
    unnamed <- is.na(data_name) | !nzchar(data_name)
    data_name[unnamed] <- paste0("Table_", which(unnamed))
    data_name <- excelSheetNames(data_name)
  }

  wb <- openxlsx::createWorkbook()

  if (length(data_list) != length(data_name)) {
    stop("Datasets number is not equal with names!")
  }

  if (is.null(filename)) filename <- "test.xlsx"

  #--- codes ---#
  analysis_info <- lapply(seq_along(data_list), function(i) {
    data <- data_list[[i]]
    info <- attr(data, "enrichment_provenance", exact = TRUE)
    if (is.list(info) && identical(info$method, "GSEA") && is.data.frame(data$gsea_df)) {
      data <- data$gsea_df
    }
    openxlsx::addWorksheet(wb, data_name[i])
    openxlsx::writeData(wb, sheet = data_name[i], x = data)

    ## styling sheet
    headerStyle <- openxlsx::createStyle(textDecoration = "Bold")
    if(!is.null(ncol(data))){
      openxlsx::addStyle(wb,
                         sheet = data_name[i], style = headerStyle,
                         rows = 1, cols = seq_len(ncol(data)), gridExpand = TRUE
      )
    }

    if(!is.null(ncol(data))){
      openxlsx::setColWidths(wb,
                             sheet = data_name[i],
                             cols = seq_len(ncol(data)), widths = "auto"
      )
    }

    if (is.list(info)) {
      provenance <- c(list(method = info$method, organism = info$organism,
                           collection = info$collection, id_type = info$id_type,
                           annotation_source = info$annotation$source,
                           annotation_version = info$annotation$version,
                           annotation_date = info$annotation$date,
                           geneset_sha256 = info$geneset_sha256, input_sha256 = info$input_sha256,
                           background_type = info$background$type,
                           background_size = if (is.null(info$background$effective)) {
                             info$background$size
                           } else length(info$background$effective)),
                      info$parameters, as.list(info$software))
      fields <- vapply(provenance, function(value) length(value) == 1L && is.atomic(value), logical(1))
      if (any(fields)) {
        return(data.frame(result_sheet = data_name[i], field = names(provenance)[fields],
                          value = unlist(lapply(provenance[fields], as.character), use.names = FALSE)))
      }
    }
    NULL
  })

  info_table <- do.call(rbind, analysis_info)
  if (!is.null(info_table)) {
    candidates <- c("analysis_info", paste0("analysis_info_", seq_len(length(data_name) + 1L)))
    info_sheet <- candidates[!tolower(candidates) %in% tolower(data_name)][1L]
    openxlsx::addWorksheet(wb, info_sheet)
    openxlsx::writeData(wb, info_sheet, info_table)
    openxlsx::setColWidths(wb, info_sheet, cols = 1:3, widths = "auto")
  }

  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  path <- file.path(dir, filename)
  openxlsx::saveWorkbook(wb, path, overwrite)
  invisible(normalizePath(path, mustWork = TRUE))
}

#' @rdname exportXlsx
#' @export
expoSheet <- exportXlsx
