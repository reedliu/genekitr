# Genekitr help site

Published source: [Genekitr User Guide](https://reedliu.github.io/genekitr/).

From the repository root, use R and Quarto to build the guide in a fresh directory.

```sh
stage=$(mktemp -d)
Rscript docs/site/prepare.R "$stage"
quarto render "$stage"
quarto preview "$stage"
```

The build reads the public guides in `docs/v2/`, the README installation example, and the package help in `man/`. Code examples are displayed as written. The site build does not run them or download annotation data.

In worked examples, show the copyable R code first, then its result table or figure.

The offline examples are displayed with checked-in plots and small result tables. Each plot has a high-resolution PNG and a downloadable vector PDF. If the example commands change, use an R library containing Genekitr 2.0.0 and run `Rscript docs/site/example-assets.R` before preparing the site. The figure script runs the user-facing examples with synthetic inputs.

The home page uses compact SVG versions drawn from the same examples. The layout is in `examples/plot-home.R`. Asset regeneration also requires `svglite`.

The rendered files from `$stage/_site/` are deployed from the root of the GitHub Pages branch `gh-pages`.
