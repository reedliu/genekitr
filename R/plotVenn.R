#' Plot overlap between gene lists
#'
#' Use a Venn diagram or UpSet plot to see which gene lists share members.
#' @param venn_list A named list of gene ID vectors.
#' @param use_venn Set to \code{FALSE} for an UpSet plot with many lists.
#' @param color Colors for gene lists, default is NULL.
#' @param alpha_degree Alpha transparency of each circle's area, default is 0.3.
#' @param venn_percent Logical to show both number and percentage in venn plot.
#' @param ... other arguments transfer to \code{plotTheme} function
#' @return A plot object showing counts of shared and unique genes. In the UpSet view,
#'   the connected dots identify the sets in each intersection.
#' @importFrom ggplot2 ggplot geom_bar aes geom_text after_stat theme
#'   element_blank scale_y_continuous geom_segment geom_point element_text
#' @importFrom rlang .data
#' @seealso \href{https://reedliu.github.io/genekitr/reference.html#plotvenn}{Online function guide}
#' @export
#' @examples
#' if (requireNamespace("ggvenn", quietly = TRUE))
#'   plotVenn(list(Tumor = c("TP53", "EGFR"), Normal = c("TP53", "BRCA1")),
#'          color = c("#B2182B", "#2166AC"))
plotVenn <- function(venn_list,
                     use_venn = TRUE,
                     color = NULL,
                     alpha_degree = 0.3,
                     venn_percent = FALSE,
                     ...) {

  #--- args ---#
  lst <- list(...) # store outside arguments in list

  #--- codes ---#
  ## Venn Diagram
  if (use_venn) {
    if (!requireNamespace("ggvenn", quietly = TRUE)) {
      stop("Install ggvenn to draw Venn diagrams.", call. = FALSE)
    }
    # if (!"label_text_size" %in% names(lst)) lst$label_text_size <- 6
    if (!"main_text_size" %in% names(lst)) lst$main_text_size <- 3
    if (!"border_thick" %in% names(lst)) lst$border_thick <- 1
    # if (!"digits" %in% names(lst)) lst$digits <- 2

    # choose color
    if (is.null(color) | length(color) != length(venn_list)) {
      message("Color length should be same with venn_list, auto assign colors...")
      if (length(venn_list) != 2) {
        color <- RColorBrewer::brewer.pal(length(venn_list), "Set1")
      } else {
        color <- ggsci::pal_lancet()(2)
      }
    }

    if(venn_percent){
      print_mode <- c('raw','percent')
    }else{
      print_mode <- 'raw'
    }
    if(is.null(names(venn_list))) names(venn_list) = paste0('group',1:length(venn_list))

    p <- ggvenn::ggvenn(venn_list,
           show_elements = F,
           show_percentage = venn_percent,
           digits = 2,
           label_sep = "\n",
           fill_color = color,
           # stroke_color = color,
           # set_name_color = color,
           fill_alpha = alpha_degree,
           text_size = lst$main_text_size ,
           set_name_size = lst$main_text_size,
           stroke_size = lst$border_thick
    )

    # p <- VennDiagram::venn.diagram(
    #   x = venn_list,
    #   filename = NULL,
    #   category.names = names(venn_list),
    #   output = TRUE,
    #   cat.cex = lst$main_text_size,
    #   main.cex = lst$main_text_size,
    #   cex = lst$main_text_size,
    #   lwd =  lst$border_thick,
    #   fontfamily = 'Arial',
    #   cat.fontfamily = 'Arial',
    #   col = color,
    #   cat.col = color,
    #   fill = sapply(color, function(x) scales::alpha(x, alpha_degree)),
    #   ext.text = F,
    #   cat.pos = 0,
    #   print.mode= print_mode,
    #   sigdigs = 2,
    #   disable.logging = TRUE,
    #   scaled = FALSE
    # ) %>%
    #   cowplot::as_grob() %>%
    #   ggplotify::as.ggplot()

    } else {
     ## ComplexUpset Diagram
    # if (!requireNamespace("ComplexUpset", quietly = TRUE)) {
    #   utils::install.packages("ComplexUpset")
    # }

    if (!"main_text_size" %in% names(lst)) lst$main_text_size <- 10
    if (!"legend_text_size" %in% names(lst)) lst$legend_text_size <- 8
    if (!"border_thick" %in% names(lst)) lst$border_thick <- 2
    if (!"legend_position" %in% names(lst)) lst$legend_position <- 'left'

    if(is.null(color))
      color <- c(
        "#B2DF8A", "#FB9A99", "#E31A1C", "#B15928", "#6A3D9A", "#CAB2D6",
        "#A6CEE3", "#1F78B4", "#FDBF6F", "#999999", "#FF7F00",
        "#223D6C", "#D20A13", "#FFD121", "#088247", "#11AA4D", "#58CDD9",
        "#7A142C", "#5D90BA", "#029149", "#431A3D", "#91612D", "#6E568C",
        "#E0367A", "#D8D155", "#64495D", "#7CC767"
      )

    if(is.list(venn_list)){
      dat <- venn_list %>% as.upset() %>%
        do.call(cbind,.) %>% as.data.frame()
    }else{
      dat <- venn_list
    }


    p <- ComplexUpset::upset(dat, colnames(dat), name = '', width_ratio=0.1,
          queries=lapply(colnames(dat), function(x){
            ComplexUpset::upset_query(set = x,
                        fill = color[which(colnames(dat)%in%x)])
          }),
          base_annotations=list(
            'Intersection size'=(
              ComplexUpset::intersection_size(
                # label height great than this will be placed inside bar
                bar_number_threshold=0.95,
                width=0.5,
                text = list(size = lst$legend_text_size/2 )
              )+ scale_y_continuous(expand=expansion(mult=c(0, 0.05)))+
                plotTheme()+
                theme(axis.text.x=element_blank(),
                      axis.ticks.x=element_blank(),
                      axis.title.x=element_blank(),
                      axis.title.y=element_blank(),
                      axis.text.y = element_text(size = (lst$legend_text_size + 3)),
                      panel.border =element_rect(colour = "black", linewidth = lst$border_thick))
            )
          ),
          matrix=ComplexUpset::intersection_matrix(
            geom=geom_point(
              shape='circle filled',
              size=3,
              stroke=0.5
            ),
            segment = geom_segment(linewidth = 0.7,color = 'grey46')
          ),
          set_sizes=(
            ComplexUpset::upset_set_size(geom=geom_bar(width=0.5),
                           position = lst$legend_position)+
            theme(
              axis.line.x=element_line(colour='black'),
              axis.ticks.x=element_line(),
              axis.title.x=element_blank(),
              axis.text.x=element_text(size = lst$legend_text_size)
            )
          ),
          stripes=ComplexUpset::upset_stripes(
            geom=ggplot2::geom_segment(linewidth=5),
            colors=c('grey95', 'white')
          ),
          sort_sets='ascending',
          sort_intersections='ascending',
          themes = ComplexUpset::upset_modify_themes(
            list(
              'intersections_matrix'=theme(text=element_text(size=lst$main_text_size))
            )
          )

    )

    # p <- sapply(venn_list, function(x) unique(unlist(venn_list)) %in% x) %>%
    #   t() %>%
    #   as.data.frame() %>%
    #   stats::setNames(., unique(unlist(venn_list))) %>%
    #   as.matrix() %>%
    #   dplyr::as_tibble(rownames = "sets") %>%
    #   tidyr::gather(item, type, -sets) %>%
    #   dplyr::filter(type) %>%
    #   dplyr::select(-type) %>%
    #   dplyr::group_by(item) %>%
    #   dplyr::summarize(sets = list(sets)) %>%
    #   ggplot(aes(x = sets)) +
    #   geom_bar() +
    #   geom_text(stat = "count", aes(label = after_stat(count)), vjust = -1, size = 3) +
    #   ggupset::scale_x_upset(name = "") +
    #   ggplot2::scale_y_continuous(name = "") +
    #   plotTheme(
    #     main_text_size = text_size,
    #     remove_grid = remove_grid,
    #     border_thick = border_thick,
    #     ...
    #   )
  }

  return(p)
}


# obj: dataframe or list
# inter_by: select column to intersect
# name_by: select column as shown names in plot
as.upset <- function(obj,
                     inter_by = "geneID",
                     name_by = "Description"){
  if(is.data.frame(obj)){
    allg_lst <- obj[,inter_by] %>%
      stringr::str_split(.,'\\/')
    names(allg_lst) = obj[,name_by]

    allg <- allg_lst %>% unlist() %>% unique()
    res <- lapply(allg_lst, function(x) allg%in%x)
    return(res)
  }else if(is.list(obj)){
    allg <- obj %>% unlist() %>% unique()
    res <- lapply(obj, function(x) allg%in%x)
    return(res)
  }

}



