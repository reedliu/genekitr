# Genekitr help site

Published source: [Genekitr User Guide](https://reedliu.github.io/genekitr/).

From the repository root, use R and Quarto to build the guide in a fresh directory.

```sh
stage=$(mktemp -d)
sh docs/site/build.sh "$stage"
python3 -m http.server --directory "$stage/_site" 8000
```

The build reads the public guides in `docs/v2/`, the README installation example, and the package help in `man/`. Code examples are displayed as written. The site build does not run them or download annotation data.

In worked examples, show the copyable R code first, then its result table or figure.

Use a Markdown blockquote (`>`) when a reader first needs a statistical idea. A short worked example can show how the number was obtained, how to read it, and what it supports. Keep methods, denominators, and settings in the main text. Link back to an existing explanation when the same term reappears. Keep these notes in the corresponding English and Chinese sections. Use natural wording in each language and keep the worked numbers and interpretation aligned.

The offline examples are displayed with checked-in plots and small result tables. Each plot has a high-resolution PNG and a downloadable vector PDF. If the example commands change, use an R library containing Genekitr 2.0.0 and run `Rscript docs/site/example-assets.R` before preparing the site. The figure script runs the user-facing examples with synthetic inputs.

The home page figures use two frozen output tables. `home-basic.csv` contains five selected terms from the [Lingula GO example](https://reedliu.github.io/genekitr/enrichment.html#go-analysis-without-a-species-orgdb) using bundle `2026-12-07-12772f9af2c5`. `home-pro.csv` contains the UAP1L1 results from the [paired GEO example](https://reedliu.github.io/genekitr/candidate-priority.html) using the 2026-12-12 panel in Genekitr 2.0.0. The horizontal intervals show one standard error on each side. `examples/plot-home.R` reads the plot data passed by the regeneration script. Asset regeneration also requires `svglite`.

The worked-guide figures use the checked-in outputs in `examples/guides/`. Regenerating them with `example-assets.R` also uses GSVA for the sample-score example and GO.db plus org.Hs.eg.db for the human GO grouping example. It reads the frozen GTEx v8 (TP53), ChIP-Atlas (TP53/CDKN1A in HCT 116) and CPTAC LUAD (matched CD274 RNA and protein) query results captured on 21 December 2026. The site itself uses the checked-in SVGs, PDFs and CSVs when rendering.

Run `Rscript docs/site/benchmark-assets.R` to redraw the benchmark figures from the aggregate scores in `examples/benchmarks/`. The [benchmark page](../v2/BENCHMARKS.md) records the data sources, software versions and comparison settings.

The English guide is served at the site root. The Chinese guide lives at `/zh/`, with its own navigation and search index. The switch links to the same page and carries through the section fragment. Use `QUARTO_BIN` to select a Quarto executable when it is outside your PATH.

Maintain Chinese headings, captions and prose in `docs/site/zh/`. Keep the English section IDs in the Chinese headings and use `<!-- block: N -->` for each shared R example or printed R result in page order. The Chinese function reference adds a Chinese index and includes the original R package help for all topics.

Deploy the complete `$stage/_site/` directory from the root of the GitHub Pages branch `gh-pages`.
