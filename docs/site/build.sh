#!/bin/sh
set -eu

if [ "$#" -ne 1 ]; then
  echo 'From the repository root, run sh docs/site/build.sh <empty-directory>.' >&2
  exit 1
fi

stage=$1
Rscript docs/site/prepare.R "$stage"
"${QUARTO_BIN:-quarto}" render "$stage"
"${QUARTO_BIN:-quarto}" render "$stage/zh"
# Copy the separately rendered project with its own navigation and search index.
mkdir -p "$stage/_site/zh"
cp -R "$stage/zh/_site/." "$stage/_site/zh/"
