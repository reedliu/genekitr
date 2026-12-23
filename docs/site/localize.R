# Build the Chinese project from the localized prose and the original code.
zh_stage <- file.path(stage, "zh")
dir.create(zh_stage)
locale <- "docs/site/zh"
stopifnot(all(file.copy(c(assets, file.path(stage, "guide.css")), zh_stage, recursive = TRUE)))

navigation <- c(
  "Genekitr User Guide" = "Genekitr 中文使用指南",
  "An R guide to gene annotation, pathway analysis and candidate evidence." =
    "从一个基因名、一列基因或一张图开始，跟着例子做。",
  "https://reedliu.github.io/genekitr/" = "https://reedliu.github.io/genekitr/zh/",
  "Genekitr hex logo" = "Genekitr 标志",
  "Release notes" = "发行说明",
  "section: Basic" = "section: 基础",
  "section: Pro" = "section: 进阶",
  "Install and quick start" = "安装与第一个例子",
  "Gene identifiers" = "查基因与转换 ID",
  "Pathway enrichment" = "通路富集",
  "Workflows & sources" = "分析流程与数据来源",
  "Input checks and single-cell" = "输入检查与单细胞",
  "Pathway scores" = "通路评分",
  "Gene evidence" = "基因证据",
  "Paired cohorts" = "配对队列",
  "Variants and structure" = "变异与蛋白结构",
  "Regulatory evidence" = "调控证据",
  "Linked figure gallery" = "联动图表",
  "Pathway figures" = "通路图表",
  "On this page" = "本页目录"
)
config <- readLines(file.path(stage, "_quarto.yml"), encoding = "UTF-8")
for (label in names(navigation)) {
  config <- gsub(label, navigation[[label]], config, fixed = TRUE)
}
home <- which(config == "      - index.qmd")
stopifnot(length(home) == 1L)
config <- append(config[-home], c("      - href: index.qmd", "        text: 首页"), after = home - 1L)
writeLines(c("lang: zh", "language:", '  search-text-placeholder: "搜索指南"', "", config),
           file.path(zh_stage, "_quarto.yml"), useBytes = TRUE)

read_guide <- function(path) readLines(path, encoding = "UTF-8", warn = FALSE)

blocks_in <- function(lines) {
  blocks <- list()
  opener <- NULL
  for (i in seq_along(lines)) {
    if (is.null(opener) && grepl("^(`{3,}|~{3,})(r|text)[[:space:]]*$", lines[i])) {
      opener <- i
      fence <- sub("(r|text)[[:space:]]*$", "", lines[i])
    } else if (!is.null(opener) && trimws(lines[i]) == fence) {
      blocks[[length(blocks) + 1L]] <- lines[opener:i]
      opener <- NULL
    }
  }
  stopifnot(is.null(opener))
  blocks
}

switcher <- function(page, chinese) {
  route <- if (page == "index.qmd") "" else sub("\\.qmd$", ".html", page)
  base <- "https://reedliu.github.io/genekitr/"
  alternate <- paste0(if (chinese) "../" else "zh/", route)
  language <- if (chinese) "en" else "zh"
  target <- if (chinese) "English" else "简体中文"
  current <- if (chinese) "简体中文" else "English"
  label <- if (chinese) "切换语言" else "Language"
  canonical <- paste0(base, if (chinese) "zh/" else "", route)
  other <- paste0(base, if (chinese) "" else "zh/", route)
  header <- c("include-in-header:", "  - text: |",
              sprintf('      <link rel="canonical" href="%s">', canonical),
              sprintf('      <link rel="alternate" hreflang="en" href="%s">', if (chinese) other else canonical),
              sprintf('      <link rel="alternate" hreflang="zh" href="%s">', if (chinese) canonical else other))
  nav <- c("", '```{=html}',
           sprintf('<nav class="guide-language" aria-label="%s">', label),
           sprintf('<span aria-current="true">%s</span>', current),
           sprintf('<a href="%s" hreflang="%s" lang="%s" rel="alternate">%s</a>', alternate, language, language, target),
           "</nav>", "<script>",
           "(function () {",
           "  const switcher = document.querySelector('.guide-language');",
           "  const link = switcher.querySelector('a');",
           "  const position = document.createComment('language switch position');",
           "  switcher.before(position);",
           "  const compact = window.matchMedia('(max-width: 991.98px)');",
           "  function placeSwitcher() {",
           "    const search = document.querySelector('.quarto-secondary-nav .quarto-search-button');",
           "    const menu = document.querySelector('#quarto-sidebar .sidebar-menu-container');",
           "    switcher.classList.toggle('in-mobile-header', compact.matches && !!search);",
           "    switcher.classList.toggle('in-sidebar', !compact.matches && !!menu);",
           "    if (compact.matches && search) search.before(switcher);",
           "    else if (!compact.matches && menu) menu.before(switcher);",
           "    else position.after(switcher);",
           "  }",
           "  function keepSection() { link.hash = window.location.hash; }",
           "  keepSection();",
           "  placeSwitcher();",
           "  compact.addEventListener('change', placeSwitcher);",
           "  window.addEventListener('hashchange', keepSection);",
           "  link.addEventListener('click', keepSection);",
           "})();", "</script>", '```', "")
  list(header = header, nav = nav)
}

build_note <- function(page, chinese) {
  if (page %in% c("index.qmd", "quick-start.qmd", "benchmarks.qmd", "workflows.qmd")) return(character())
  if (page == "reference.qmd") {
    note <- if (chinese) "此页函数签名对应 GitHub 上的 `v2` 分支。" else
      "These function signatures describe the GitHub `v2` branch."
  } else {
    note <- if (chinese) "本页示例默认使用 GitHub 的 `v2` 分支。各小节会注明其他适用版本。" else
      "Use the GitHub `v2` branch for this page unless a section specifies another build."
  }
  link <- if (chinese) "[查看安装方式](quick-start.qmd#choose-a-build)" else
    "[Choose an installation](quick-start.qmd#choose-a-build)"
  c("", paste(note, link), "")
}

add_switcher <- function(lines, page, chinese) {
  end <- which(lines == "---")[2L]
  stopifnot(!is.na(end))
  switch <- switcher(page, chinese)
  c(lines[seq_len(end - 1L)], switch$header, "---", switch$nav, build_note(page, chinese),
    lines[seq.int(end + 1L, length(lines))])
}

pages <- list.files(stage, pattern = "\\.qmd$")
translated <- list.files(locale, pattern = "\\.qmd$")
stopifnot(identical(pages, translated))
for (page in pages) {
  english <- read_guide(file.path(stage, page))
  chinese <- read_guide(file.path(locale, page))
  if (page == "reference.qmd") {
    first_topic <- grep('^<span id="functions-', english)[1L]
    first_letter_links <- grep("^\\[A\\]\\(#functions-a\\)", english)[1L]
    chinese <- c(chinese, "", english[first_letter_links:(first_topic - 1L)], "",
                 '```{=html}', '<div lang="en">', '```', "",
                 english[first_topic:length(english)],
                 '```{=html}', "</div>", '```')
  } else {
    blocks <- blocks_in(english)
    markers <- grep("^<!-- block: [0-9]+ -->$", chinese)
    ids <- as.integer(sub("^<!-- block: ([0-9]+) -->$", "\\1", chinese[markers]))
    if (!identical(ids, seq_along(blocks))) {
      stop(page, ": Chinese block markers must follow the English code blocks in order.")
    }
    for (i in rev(seq_along(markers))) {
      chinese <- append(chinese[-markers[i]], blocks[[i]], after = markers[i] - 1L)
    }
  }
  writeLines(add_switcher(english, page, FALSE), file.path(stage, page), useBytes = TRUE)
  writeLines(add_switcher(chinese, page, TRUE), file.path(zh_stage, page), useBytes = TRUE)
}
