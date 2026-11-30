# Versioning and compatibility strategy

Reviewed: 2026-11-30. This is a design policy for the Genekitr development fork,
not a claim that all migration safeguards are already implemented.

## Decision

Keep the R package name genekitr and iterate toward 2.0 in the existing
reedliu/genekitr fork on develop/v2. A second paper or major version does not
require a second repository or package name. Reconsider a separate package only
if an independently usable component warrants its own lifecycle.

This supersedes the tentative suggestion to create a separate genekitr2 package.
No genekitr2 repository has been created.

## What clusterProfiler actually does

- Historical commits from 2020 (3.19.0) and 2021 (4.1.0) retain Package:
  clusterProfiler and the same enrichGO argument signature.
- NEWS records 4.0.0 as a Bioconductor 3.13 release.
- compareCluster gained GSEA support in December 2021 and a GSEA formula
  interface in January 2022, extending an existing entry point.
- A legacy summary(compareClusterResult) method warns and forwards to
  as.data.frame(), giving a specific migration path rather than immediately
  removing the operation. This pattern existed before v4.
- Plotting responsibilities were moved to enrichplot, and result-class
  definitions to DOSE, before v4. Current plotting functions are re-exported,
  retaining familiar entry points despite implementation boundaries.
- The repository exposes devel and a RELEASE_3_22 branch. Its README separates
  Bioconductor installation from GitHub development installation. An observed
  branch is not a guarantee of indefinite support or the latest stable release.

These are examples of continuity, not proof of universal backward compatibility.
The current development engine differs from the historical engine; version,
annotation, algorithm and defaults can all affect numerical results.

## Genekitr policy

1. Preserve transId(), genInfo(), genORA() and genGSEA() signatures and documented
   return layouts while new audit and single-cell workflows are opt-in.
2. Add evidence through new interfaces or an explicit new-result mode. Do not
   silently replace a data frame with a nested result object.
3. Record input, parameters, mapping decisions, package/engine versions and
   annotation versions. Legacy behavior and reproducible numerical results are
   distinct promises.
4. Treat corrections to wrong mapping or statistics as explicit behavior changes:
   document the cause, affected inputs and expected result changes. Do not keep
   known wrong results merely for numerical compatibility.
5. When retiring an interface, supply a replacement and migration example,
   initially warn where feasible, and state removal timing explicitly.
6. Keep master as the existing baseline and develop/v2 for current experimental
   work. Release 2.0 only after compatibility, accuracy and usability gates pass.
   Archive releases with Git tags and environment/data manifests.
7. Preserve existing plotting inputs and provide explicit adapters for new result
   objects. Store analysis metadata separately from presentation filters.
8. Add legacy API regression fixtures and an R/dependency support matrix before
   the 2.0 release. These safeguards are planned, not delivered by auditId alone.
9. Distinguish software version, paper edition, database release and web-service
   deployment in the documentation.

## Competitive overlap requiring further validation

The current clusterProfiler devel DESCRIPTION and NEWS already describe
interpretation, evidence, perturbation/pathway evidence and mechanism reports.
Consequently, evidence cards, AI interpretation or generic cross-condition
comparison alone cannot be claimed as novel relative to its current work.

Focus Genekitr validation on a specific end-to-end task: approachable single-cell
functional interpretation with traceable ID handling, cell-type-specific
backgrounds, donor-aware evidence where the data support it, and explicit
distinctions between missing evidence and negative evidence. Novelty and
benefits must be demonstrated against versioned competitor workflows, not
inferred from feature names. Development features must be distinguished from
released and peer-reviewed claims.

## Sources

- Historical v3 DESCRIPTION and enrichGO:
  https://github.com/YuLab-SMU/clusterProfiler/tree/40b43af8fd96ebdb96fd65c370cefd49355176e1
- Historical early-v4 DESCRIPTION and enrichGO:
  https://github.com/YuLab-SMU/clusterProfiler/tree/0bb19852a18f4cc96f0124feb51eebffe1b50482
- Current development snapshot reviewed:
  https://github.com/YuLab-SMU/clusterProfiler/tree/296f50e0127d98a2eb6b7a82185179b39137b2e5
- Release and migration history:
  https://github.com/YuLab-SMU/clusterProfiler/blob/devel/NEWS.md
- Plotting re-exports:
  https://github.com/YuLab-SMU/clusterProfiler/blob/devel/R/enrichplot.R
- Legacy warning and forwarding:
  https://github.com/YuLab-SMU/clusterProfiler/blob/devel/R/compareCluster.R
