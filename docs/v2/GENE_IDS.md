# Convert and verify gene identifiers

One gene can appear as a name, a short symbol or a database number. For example, `TP53` is the symbol and `7157` identifies its human NCBI Gene record. To join an expression table with a pathway table, use the same identifier system and species in both.

Use `transId()` to convert IDs, `genInfo()` to inspect a gene record, and `auditId()` to review mapping decisions against a fixed reference.

See the [identifier conversion benchmark](BENCHMARKS.md#gene-identifier-conversion) for the mixed ID challenge, the human and mouse 10x feature results, and lookup timing.

## Look up an Entrez Gene ID

For a quick lookup, give `transId()` a gene symbol. The first lookup may download and cache the shared annotation.

```r
library(genekitr)
transId("TP53", to = "entrez", keepNA = TRUE)
```

<!-- lookup-result -->

## Trace a retired Gene ID

Use `transId()` to see where an old ID or alias maps. Then use `genInfo(history = TRUE)` to inspect the change in the gene record.

```r
library(genekitr)
transId(c("6248", "RSC1A1"), to = "symbol", keepNA = TRUE)
genInfo("DDI2", history = TRUE, unique = TRUE)$history
```

<!-- history-result -->

`keepNA = TRUE` keeps a row for any input that could not be resolved. Keep the original input IDs alongside converted IDs when joining tables.

## Audit against a local reference

Start by checking which inputs have a unique answer. If an alias points to two genes, keep both candidates and use the species, source or original ID to resolve it before joining tables. Keep the unresolved rows as a record of what could not be linked.

Supply one canonical `gene_id` per reference row plus the relevant symbols and aliases. The example below uses a small synthetic reference and runs offline.

```r
library(genekitr)
reference <- data.frame(
  gene_id = c("gene-A", "gene-B"),
  symbol = c("GENEA", "GENEB"),
  alias = c("OLD_A; SHARED", "GENEA; SHARED")
)
result <- auditId(
  c("GENEA", "OLD_A", "SHARED", "UNKNOWN", "GENEA"),
  reference,
  source = "synthetic example",
  release = "example-1",
  organism = "synthetic"
)
result$summary
result$mapping
result$candidates
```

<!-- audit-result -->
