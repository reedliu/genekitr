writeMarkerReport <- function(result) {
  escape <- function(x) {
    x <- as.character(x)
    x[is.na(x)] <- "未标明"
    x <- gsub("&", "&amp;", x, fixed = TRUE)
    x <- gsub("<", "&lt;", x, fixed = TRUE)
    x <- gsub(">", "&gt;", x, fixed = TRUE)
    gsub('"', "&quot;", x, fixed = TRUE)
  }
  table <- function(data, headings, caption) {
    if (!nrow(data)) return(character())
    cells <- lapply(data, function(column) paste0("<td>", escape(column), "</td>"))
    rows <- do.call(paste0, cells)
    c('<div class="scroll"><table>', paste0("<caption>", caption, "</caption>"),
      paste0('<thead><tr><th scope="col">', paste(headings, collapse = '</th><th scope="col">'),
             "</th></tr></thead><tbody>"),
      paste0("<tr>", rows, "</tr>"), "</tbody></table></div>")
  }
  evidenceTable <- function(records) {
    columns <- c("gene", "source", "original_label", "original_tissue")
    table(unique(records[columns]), c("基因", "数据库", "原始细胞标签", "记录的组织"), "数据库记录")
  }
  cell_names <- c(microglia = "小胶质细胞", platelet = "血小板",
                  "alveolar type ii cell" = "II 型肺泡上皮细胞", macrophage = "巨噬细胞",
                  monocyte = "单核细胞", "B cell" = "B 细胞", "T cell" = "T 细胞",
                  astrocyte = "星形胶质细胞", oligodendrocyte = "少突胶质细胞")
  candidates <- result$candidates
  evidence <- split(result$evidence, result$evidence$cell_type)
  cards <- lapply(seq_len(nrow(candidates)), function(i) {
    row <- candidates[i, ]
    name <- row$cell_type
    label <- cell_names[name]
    if (!is.na(label)) name <- paste0(label, "（", name, "）")
    support <- if (row$genes_in_tissue) row$tissue_support else paste("组织未标明 ·", row$genes)
    agreement <- if (nzchar(row$shared_tissues)) {
      paste("两库记录到同一基因、细胞类型和组织 ·", row$shared_tissues)
    } else if (row$catalogues > 1L) {
      "两库均有记录，组织或对应基因有差异，或组织未标明。"
    } else {
      "当前查询在一个数据库中找到此候选。"
    }
    sources_summary <- if (nzchar(row$shared_tissues)) {
      paste("两库同组织记录 ·", row$shared_tissues)
    } else {
      paste0(row$catalogues, " 个数据库有记录")
    }
    c('<details class="candidate"><summary>',
      paste0("<strong>", escape(name), "</strong><span>", escape(support), "</span><small>",
             escape(sources_summary), "</small>"),
      "</summary>", paste0('<p class="detail">', escape(agreement), "</p>"),
      evidenceTable(evidence[[row$cell_type]]), "</details>")
  })
  queries <- result$queries
  scope <- if (is.null(result$tissue)) "全部组织" else result$tissue
  org <- if (result$organism == "human") "人" else "小鼠"
  sources <- result$sources
  source_status <- ifelse(sources$status == "available", "已读取", "未能读取")
  sources_html <- paste0('<li><a href="', escape(sources$url), '">', escape(sources$source),
                         '</a> · ', escape(sources$version), ' · ', source_status, '</li>')
  partial <- if (any(sources$status == "unavailable")) {
    paste0('<p class="notice">未能读取 ', escape(toString(sources$source[sources$status == "unavailable"])),
           "。候选仅基于已读取的数据库。</p>")
  }
  context <- if (length(unique(queries$gene)) == 1L) {
    "单个基因可能关联多种细胞。可以补充样本组织和同一样本中的其他 marker，缩小候选范围。"
  } else {
    "同一组织里匹配到的不同基因越多，候选越靠前。数据库记录可能来自同一研究，细胞身份仍需结合样本验证。"
  }
  used <- c("input", "gene", "candidate_types", "other_types")
  html <- c(
    '<!doctype html><html lang="zh-CN"><head><meta charset="utf-8">',
    '<meta name="viewport" content="width=device-width, initial-scale=1">',
    '<title>Genekitr 细胞 marker 查询</title><style>',
    'body {margin:0;background:#f3f6f7;color:#182c31;font:16px/1.65 system-ui,sans-serif}',
    'main {max-width:920px;margin:0 auto;padding:2.4rem 1.1rem 3rem}',
    'h1,h2 {line-height:1.25} h1 {margin:.2rem 0 .4rem} h2 {margin-top:2rem}',
    'p {margin:.5rem 0} .meta {color:#435c66} .notice {border-left:4px solid #a25912;padding:.4rem .8rem}',
    '.candidate {background:white;border:1px solid #c7d8de;border-radius:10px;margin:.6rem 0}',
    'summary {cursor:pointer;padding:.75rem 1rem} summary span,summary small {display:block;color:#435c66}',
    '.detail {margin:0 .9rem .7rem} .scroll {overflow:auto}',
    'table {border-collapse:collapse;width:100%;background:white}',
    'td,th {text-align:left;padding:.48rem .7rem;border-bottom:1px solid #dde6e8;overflow-wrap:anywhere}',
    'caption {text-align:left;padding:.3rem .7rem;color:#435c66} a {color:#115a78}',
    '</style></head><body><main><h1>细胞 marker 查询</h1>',
    paste0('<p class="meta">', org, " · ", escape(scope), " · ",
           escape(toString(queries$input)), "</p>"),
    partial, "<h2>先看候选细胞</h2>", paste0("<p>", context, "</p>"),
    if (!nrow(candidates)) "<p>所选范围内未找到匹配记录。可展开下方的其他记录，或核对物种和基因名称。</p>",
    unlist(cards, use.names = FALSE),
    "<h2>每个基因能对应多少种细胞</h2>",
    table(queries[used], c("输入", "匹配基因", "范围内候选数", "范围外或组织不明"),
          "同一候选可由多个输入基因共同支持"),
    if (nrow(result$other_tissues)) c("<details><summary>范围外或组织未标明的记录</summary>",
                                    evidenceTable(result$other_tissues), "</details>"),
    "<h2>数据库来源</h2><ul>", sources_html, "</ul></main></body></html>"
  )
  path <- tempfile("genekitr-cell-marker-", fileext = ".html")
  writeLines(enc2utf8(html), path, useBytes = TRUE)
  path
}
