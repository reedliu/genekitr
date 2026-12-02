exprDice <- function(ids) {
  table <- utils::read.csv(exprArchive("dice"), check.names = FALSE)
  groups <- names(table)[-1L]
  if (!identical(names(table)[1L], "gene") ||
      !all(c(exprDiceGroups("resting"), exprDiceGroups("activated")) %in% groups)) {
    stop("The DICE mean TPM fields have changed.", call. = FALSE)
  }

  connection <- unz(exprArchive("dice_symbols"), "rna_immune_cell_schmiedel.tsv", open = "r")
  on.exit(close(connection))
  map <- utils::read.delim(connection, check.names = FALSE, quote = "")
  symbols <- map[["Gene name"]][match(exprGeneKey(table$gene), exprGeneKey(map$Gene))]
  hits <- exprMatches(ids, table$gene, symbols)
  dplyr::bind_rows(lapply(which(lengths(hits) == 1L), function(i) {
    row <- hits[[i]]
    label <- symbols[row]
    if (is.na(label) || !nzchar(label)) label <- exprGeneKey(table$gene[row])
    values <- as.numeric(table[row, groups])
    measured <- is.finite(values)
    exprRows(i, ids[i], label, groups[measured], values[measured], "TPM", statistic = "mean")
  }))
}

exprDiceGroups <- function(state) {
  groups <- paste0("T cell, ", c("CD4", "CD8"), ", naive")
  if (state == "activated") paste(groups, "[activated]") else groups
}

exprActivation <- function(data) {
  dice <- data[data$atlas == "dice", , drop = FALSE]
  empty <- data.frame(input_row = integer(), input_id = character(), gene = character(),
                      cell_type = character(), resting = numeric(), activated = numeric(),
                      delta = numeric(), fold_change = numeric(), unit = character())
  rows <- split(seq_len(nrow(dice)), dice$input_row)
  comparisons <- lapply(rows, function(i) {
    group <- dice$group[i]
    resting <- dice$expression[i][match(exprDiceGroups("resting"), group)]
    activated <- dice$expression[i][match(exprDiceGroups("activated"), group)]
    out <- data.frame(input_row = dice$input_row[i[1L]], input_id = dice$input_id[i[1L]],
                      gene = dice$gene[i[1L]], cell_type = c("Naive CD4 T cell", "Naive CD8 T cell"),
                      resting = resting, activated = activated, delta = activated - resting,
                      fold_change = activated / ifelse(resting > 0, resting, NA_real_), unit = "TPM")
    out[is.finite(resting) & is.finite(activated), , drop = FALSE]
  })
  dplyr::bind_rows(c(list(empty), comparisons))
}
