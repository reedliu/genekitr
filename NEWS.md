# genekitr development version

- `genORA()` and `genGSEA()` explain empty results and can retain them with `on_empty = "return"`. Both can be saved with `exportEnrich()` for offline inference replay.

# genekitr 2.0.0

## Upgrading from 1.x

- `genORA()` uses a hypergeometric test with an explicit eligible background. `genGSEA()` uses the fgsea engine. Recheck the annotation release, gene IDs, background or ranking, and analysis settings when comparing with results produced by older engines.
- PubMed search moves to the companion package genekitrAgent. Replace `genekitr::getPubmed()` with `genekitrAgent::getPubmed()`. Natural-language analysis is available through `genekitrAgent::genAsk()`.

## Installation and on-demand data

- The source package includes the paired GEO cohort catalogue. The first gene-level query downloads the fixed reference for offline reuse. The human GPSAdb preview is available on demand with `options(genekitr.reg_reference = TRUE)`.
- `edgeR`, `ggvenn` and `ggraph` are optional for pseudobulk differential expression, Venn diagrams and enrichment network or GO maps.

## Gene identifiers and candidate evidence

- Audit ID mappings with `auditId()`, inspect original and resolved IDs, and trace retired NCBI Gene IDs using `genInfo(history = TRUE)`.
- Review source-linked molecular evidence using `genContext()`. Compare paired expression across GEO studies with `genCohort()` and review candidate support with `genPrioritize()`.
- Use `genVariant()` and `genStructure()` to inspect variant records and the available protein structure evidence.

## Enrichment and visualization

- Check mappings, rankings and gene-set coverage with `checkEnrich()`. Compare groups with `compareORA()` and `compareGSEA()`, and export replayable comparison results with `exportEnrich()`.
- Use `simplifyEnrich()` to group related pathways and `viewGO()` to recover the original GO terms. Use `pathwayScore()` to score pathways per sample.
- Analyze sample-level single-cell counts with `cellBulk()`, `cellDE()` and `cellEnrich()`. Use `plotPanel()` for linked evidence figures and `exportXlsx()` for tables.
