# Genekitr 2 development

Development fork: https://github.com/reedliu/genekitr
Check the installed version with `packageVersion("genekitr")`. The protein and variant walkthrough uses 1.3.0.9069 or later.

This fork is an incremental development workspace. Its new functions are
experimental; the upstream package and published web server remain separate.

## Implemented development capabilities

- An opt-in offline ID audit API, auditId().
- An opt-in enrichment input diagnostic API, checkEnrich(), with ranking,
  foreground/background and gene-set coverage checks.
- One mapping row for every original input, including repeats and missing values.
- Candidate evidence with reference row numbers, exact/alias match types,
  ambiguity, selection decisions, and explicit provenance labels.
- Detection of distinct input strings resolving to the same gene.
- Grouped ORA and GSEA from complete DE tables, with audited IDs, group-specific
  backgrounds, and contributing genes linked to their original input rows.
  See the [single-cell walkthrough](INPUT_DIAGNOSTICS.md#from-a-single-cell-de-table-to-pathway-evidence).
- Human gene context from GTEx, TCGA and the Blood Atlas, with scoped PubMed evidence.
  See the [gene context guide](GENE_CONTEXT.md).
- Offline regression tests and a focused GitHub Actions workflow.

The reference snapshot must supply canonical gene_id values. The function does
not infer a species, download annotations, certify a reference, or invent its
release. This makes the audit deterministic and suitable for fixed snapshots.
Synthetic test references validate behavior, not real-world mapping accuracy.

## Install the development package

After installing the existing package dependencies, install the development
branch explicitly:

~~~r
remotes::install_github("reedliu/genekitr", ref = "develop/v2")
~~~

The published CRAN package does not yet contain auditId().

## Try the prototype without installing the whole package

From a checkout of develop/v2:

~~~r
source("R/auditId.R")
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

strict policy gives exact identifiers precedence over aliases, resolves only a
unique preferred gene, and retains all candidate evidence. all policy marks all
candidates selected but does not invent a single gene assignment when there is
more than one. selected is a policy outcome, not a confidence score.

Run the isolated regression suite:

~~~sh
Rscript -e 'source("R/auditId.R"); source("R/checkEnrich.R"); testthat::test_dir("tests/testthat", reporter = "summary", stop_on_failure = TRUE)'
~~~

## Next increments

1. Adapt versioned annotation snapshots to the explicit reference schema,
   recording their source, release, species, build and checksum.
2. Extend the delivered ORA/GSEA input diagnostics with explicit mapped-ID hand-off and reproducible analysis manifests.
3. Extend pathway evidence summaries and interactive result exploration.
4. Validate sensitivity diagnostics and donor-level analyses before exposing
   specificity or robustness claims.

Existing transId(), genInfo(), genORA(), and genGSEA() behavior is preserved.
The first increment does not implement a web interface or single-cell inference.

Full Chinese product plan: [ROADMAP.zh-CN.md](ROADMAP.zh-CN.md).

Version strategy and competitor findings: [VERSIONING.md](VERSIONING.md).

Enrichment input diagnostic examples: [INPUT_DIAGNOSTICS.md](INPUT_DIAGNOSTICS.md).

ID conversion evaluation: [protocol](ID_BENCHMARK.md), with frozen human pilot outputs under benchmarks/results in the repository.

[Protein structure and confidence](STRUCTURE.md)

[Compare candidate genes across paired GEO cohorts](PRIORITY.md)
