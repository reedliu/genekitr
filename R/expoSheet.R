#' Write multiple tables to an Excel workbook
#'
#' Save named tables as separate worksheets for sharing or review.
#' @param data_list List of datasets, including results from \code{genORA()}
#'   and \code{genGSEA()}.
#' @param data_name Character of data names.
#' @param filename A character string naming an xlsx file.
#' @param dir A character string naming output directory.
#' @param overwrite If TRUE, overwrite any existing file.
#' @importFrom rlang .data
#' @importFrom openxlsx createWorkbook addWorksheet writeData createStyle addStyle setColWidths
#'   saveWorkbook
#'
#' @return Writes an XLSX file in \code{dir}. For a \code{genGSEA()} result, the
#'   worksheet contains \code{gsea_df}. When enrichment provenance is available, a
#'   separate worksheet records the analysis settings.
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#exportxlsx}{Online function guide}
#' @export
#' @examples
#' exportXlsx(list(mtcars, ToothGrowth), c("Cars", "Teeth"),
#'           filename = "tables.xlsx", dir = tempdir())
exportXlsx <- function(data_list,
                      data_name,
                      filename = NULL,
                      dir = tempdir(),
                      overwrite = TRUE) {

  #--- args ---#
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
  openxlsx::saveWorkbook(wb, file.path(dir, filename), overwrite)
}

#' @rdname exportXlsx
#' @export
expoSheet <- exportXlsx
