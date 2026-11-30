# Development validation

## Third increment: mapping evaluation

Date: 2026-11-30
Package version: 1.3.0.9002

- All three offline regression suites passed in isolated and package contexts.
- scoreIdMappings() help example and benchmark script syntax passed.
- R CMD check with --no-manual --no-vignettes --no-examples and
  _R_CHECK_FORCE_SUGGESTS_=false: 0 errors, 0 warnings, 0 notes.
- A frozen HGNC-based pilot ran 480 queries across seven labelled profiles
  from shared tool families. Data ages, completed/error calls and raw outputs
  are archived; no universal accuracy or AUC claim is made.
- Current scoring reproduced the archived metrics byte-for-byte from frozen
  predictions, without contacting any mapping service.
- Positional index access in auditId() reproduced the original audit table,
  predictions and run statuses byte-for-byte on 205,219 reference rows and
  480 queries. Observed mapping-call times were 121.744 s before and 4.969 s
  after, on the same machine, one run each. This is an engineering check,
  not a controlled cross-tool speed comparison.
- The frozen pilot evaluated mapping code before the index optimization
  (development mapping version 1.3.0.9001); output equivalence was checked
  separately. The new scorer and optimization ship together as 1.3.0.9002.
- Source-level discordance review, mouse inputs, hard negatives, real user
  datasets and an independent held-out evaluation remain outstanding.

## Second increment: enrichment input diagnostics

Date: 2026-11-30
Package version: 1.3.0.9001
Environment: R 4.6.1, macOS arm64

- auditId and checkEnrichInput regression suites passed in isolated and package contexts.
- Development README, diagnostic guide, and both new API help examples ran offline.
- Diagnostic example confirmed five supplied ORA background genes versus four effective annotated genes.
- Documentation relative links and git diff --check passed.
- R CMD check with --no-manual --no-vignettes --no-examples and
  _R_CHECK_FORCE_SUGGESTS_=false: 0 errors, 0 warnings, 0 notes.
- Existing optional plotting packages remain unavailable locally as listed below.
  Package-wide examples, PDF manual and vignettes were not tested.
- This validates diagnostic behavior on synthetic cases, not biological accuracy,
  downstream legacy-engine conversion parity, donor inference, or clinical claims.

The expanded Linux workflow sources both new API files and runs the full offline
test directory. Pushes changing only documentation do not repeat these tests.

## First increment: ID mapping audit

Date: 2026-11-30
Package version: 1.3.0.9000
Environment: R 4.6.1, macOS arm64

## Results

- Isolated auditId regression suite: 43 assertions passed.
- Package-context devtools::test(): 43 assertions passed.
- New auditId Rd example: executed successfully offline.
- R CMD check with --no-manual --no-vignettes --no-examples and
  _R_CHECK_FORCE_SUGGESTS_=false: 0 errors, 0 warnings, 0 notes.
- Package installation, namespace loading, syntax, documentation consistency,
  dependency analysis and package tests passed under that configuration.
- git diff --check passed before commit.

## Scope

The initial check with forced suggested dependencies stopped because these
existing optional packages are not installed locally: ComplexUpset, GOplot, tm,
treemap, rrvgo, wordcloud. The completed check did not require them. Full package
examples, PDF manual, and vignettes were not checked. The new API example was
checked separately.

Synthetic fixtures exercise matching semantics and edge cases. They do not
establish biological mapping accuracy, performance at annotation-database scale,
or improved single-cell interpretation. Those require subsequent benchmarks.

The GitHub Actions workflow sources only R/auditId.R and runs its offline tests
with testthat, without installing the package's complete enrichment stack.

## CI dependency repair

The initial Linux CI runs failed before tests: fs 2.1.0 required libuv headers, so testthat was not installed. The workflow now selects the bundled libuv build and fails immediately if testthat cannot load. This is an environment fix; mapping code is unchanged.
