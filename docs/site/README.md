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

The rendered files from `$stage/_site/` are deployed from the root of the GitHub Pages branch `gh-pages`.
