# MGI reference-defined mapping pilot

This is an exploratory pipeline run, not a validated superiority claim.
The frozen reference, tool data ages, profiles and error handling are described in manifest.json and the benchmark protocol.

The mouse benchmark uses 480 queries sampled from MGI reports. Each of four
unique-target strata contains 100 inputs. The remaining cases are 40 shared
aliases and 40 artificial negatives. MGI is the reference for mouse and HGNC
is the reference for the separate human evaluation.

OrgDb fallback preserved all baseline mouse predictions and recovered two
additional correct unique assignments, `Trdn-as` and `ENSMUSG00000128988`.
Correct yield rose from 348/400 to 350/400. Four discordant unique assignments
remain. Historical symbols had the lowest correct yield at 68/100, followed by
Ensembl genes at 87/100. The two human Genekitr profiles reproduced their
previous predictions and statuses on both HGNC sets with the same annotation
cache files. [Human evaluation](../orgdb-supplement-2026-11-30/REPORT.md).

Some DAVID, bioDBnet and MyGene batches had incomplete or rejected responses.
Their completion columns show how much of each task ran. The run-status and
response files retain the failure details. Compare fully completed profiles
when evaluating coverage under the same denominator.

## Unique-target tasks

| Profile | Queries | Completed | Return coverage | Correct yield | Selective accuracy |
| --- | ---: | ---: | ---: | ---: | ---: |
| AnnotationDbi | 400 | 100.0% | 79.2% | 78.2% | 100.0% |
| bioDBnet | 400 | 93.8% | 72.8% | 71.8% | 100.0% |
| clusterProfiler_bitr | 400 | 100.0% | 79.2% | 78.2% | 100.0% |
| DAVID | 400 | 87.5% | 47.0% | 46.8% | 99.5% |
| Ensembl_BioMart | 400 | 100.0% | 75.0% | 74.2% | 100.0% |
| gconvert | 400 | 100.0% | 38.0% | 36.8% | 99.3% |
| genekitr_audit_candidates | 400 | 100.0% | 88.0% | 85.5% | 99.7% |
| genekitr_audit_strict | 400 | 100.0% | 85.8% | 85.5% | 99.7% |
| genekitr_v2_exact_symbol | 400 | 100.0% | 88.0% | 87.0% | 98.9% |
| genekitr_v2_orgdb | 400 | 100.0% | 88.5% | 87.5% | 98.9% |
| mygene | 400 | 75.0% | 61.8% | 60.8% | 100.0% |

## Ambiguous reference associations

| Profile | Completed | Candidate precision | Candidate recall | Exact-set yield | Forced uniqueness |
| --- | ---: | ---: | ---: | ---: | ---: |
| AnnotationDbi | 100.0% | 92.4% | 83.0% | 80.0% | 2.5% |
| bioDBnet | 100.0% | 92.4% | 83.0% | 80.0% | 2.5% |
| clusterProfiler_bitr | 100.0% | 92.4% | 83.0% | 80.0% | 2.5% |
| DAVID | 62.5% | NA | 0.0% | 0.0% | 0.0% |
| Ensembl_BioMart | 100.0% | 100.0% | 96.6% | 92.5% | 7.5% |
| gconvert | 100.0% | 0.0% | 0.0% | 0.0% | 5.0% |
| genekitr_audit_candidates | 100.0% | 82.7% | 97.7% | 75.0% | 2.5% |
| genekitr_audit_strict | 100.0% | 0.0% | 0.0% | 0.0% | 2.5% |
| genekitr_v2_exact_symbol | 100.0% | 95.0% | 43.2% | 0.0% | 100.0% |
| genekitr_v2_orgdb | 100.0% | 95.0% | 43.2% | 0.0% | 100.0% |
| mygene | 0.0% | NA | NA | 0.0% | NA |

## Easy artificial negatives

| Profile | Completed | False acceptance among completed | Correct rejection yield |
| --- | ---: | ---: | ---: |
| AnnotationDbi | 100.0% | 0.0% | 100.0% |
| bioDBnet | 100.0% | 0.0% | 100.0% |
| clusterProfiler_bitr | 100.0% | 0.0% | 100.0% |
| DAVID | 100.0% | 0.0% | 100.0% |
| Ensembl_BioMart | 100.0% | 0.0% | 100.0% |
| gconvert | 100.0% | 0.0% | 100.0% |
| genekitr_audit_candidates | 100.0% | 0.0% | 100.0% |
| genekitr_audit_strict | 100.0% | 0.0% | 100.0% |
| genekitr_v2_exact_symbol | 100.0% | 0.0% | 100.0% |
| genekitr_v2_orgdb | 100.0% | 0.0% | 100.0% |
| mygene | 100.0% | 0.0% | 100.0% |

## Interpretation limits

- Mouse Gene records with usable Entrez cross-references and GRCm39 model annotations. The pilot excludes damaged inputs and protein IDs.
- Data releases differ across tools; historical aliases may legitimately differ. Disagreements need source-level adjudication.
- Audit strict output is a unique-assignment policy, not an all-candidate retrieval policy; its selected outputs will abstain on ambiguity.
- The current-all profile retrieves candidates and is not expected to optimize unique-assignment metrics.
- Error and unsupported statuses stay visible. They never count as correct negative rejection.
- Artificial negatives are an easy sanity check, not real-world specificity evidence.
- Shared-alias truth is the MGI candidate association set.
- Candidate precision/recall use completed calls only; consult completion counts.
- Cluster bootstrap intervals apply to this selected corpus, not all future inputs; they are pointwise exploratory intervals, without multiplicity adjustment.
- The unique-task aggregate equally weights four selected strata, not an observed user-input distribution.
- Discordances are joined to raw outputs in discordance-review.tsv for source-level adjudication.
- Timing is descriptive; cache warmth, network and batching are not standardized.
- No ROC-AUC or PR-AUC is reported without comparable validated confidence scores.
