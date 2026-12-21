# Convert and verify gene identifiers

Use `transId()` for ID conversion, `genInfo()` for a gene record, and `auditId()` to review decisions against a fixed reference.

## Trace a retired Gene ID

These examples use the shared annotation for supported organisms. The first lookup may download and cache the reference.

```r
library(genekitr)
transId("TP53")                           # Entrez Gene ID 7157
transId(c("6248", "RSC1A1"), to = "symbol")
genInfo("DDI2", history = TRUE, unique = TRUE)$history
```

The two inputs resolve to DDI2. Its NCBI Gene ID history shows `6248 -> 84301 (2026-10-22)`. The date is the last change in the chain. Use `keepNA = TRUE` in conversions to retain unresolved rows. See [Gene ID examples](https://reedliu.github.io/genekitr/gene-ids.html#geninfo) for mouse records, multiple old IDs and missing values.

## Audit against a local reference

Supply an explicit reference with one canonical `gene_id` per row, gene symbols and aliases, and record the source, release and organism. This example works offline.

~~~r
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
result$mapping
result$candidates
result$summary
~~~

The default strict policy prioritizes an exact identifier over aliases. Inspect `result$candidates` for competing matches and `result$summary` for mapping counts.
