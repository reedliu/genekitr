# HGNC reference-defined mapping pilot

This is an exploratory pipeline run, not a validated superiority claim.
The frozen reference, tool data ages, profiles and error handling are described in manifest.json and the benchmark protocol.

## Unique-target tasks

| Profile | Queries | Completed | Return coverage | Correct yield | Selective accuracy |
| --- | ---: | ---: | ---: | ---: | ---: |
| AnnotationDbi | 400 | 100.0% | 87.0% | 85.8% | 99.7% |
| bioDBnet | 400 | 100.0% | 82.5% | 81.2% | 99.7% |
| clusterProfiler_bitr | 400 | 100.0% | 87.0% | 85.8% | 99.7% |
| DAVID | 400 | 100.0% | 45.2% | 44.8% | 98.9% |
| Ensembl_BioMart | 400 | 100.0% | 60.2% | 57.5% | 99.1% |
| gconvert | 400 | 100.0% | 29.2% | 28.0% | 100.0% |
| genekitr_audit_candidates | 400 | 100.0% | 96.2% | 92.5% | 99.5% |
| genekitr_audit_strict | 400 | 100.0% | 93.0% | 92.5% | 99.5% |
| genekitr_current_all | 400 | 100.0% | 96.2% | 91.8% | 100.0% |
| genekitr_current_unique | 400 | 100.0% | 96.2% | 95.0% | 98.7% |
| genekitr_legacy_unique | 400 | 100.0% | 96.2% | 95.0% | 98.7% |
| genekitr_v2_exact_symbol | 400 | 100.0% | 96.2% | 95.5% | 99.2% |
| mygene | 400 | 100.0% | 87.2% | 85.2% | 99.7% |

## Ambiguous reference associations

| Profile | Completed | Candidate precision | Candidate recall | Exact-set yield | Forced uniqueness |
| --- | ---: | ---: | ---: | ---: | ---: |
| AnnotationDbi | 100.0% | 94.1% | 96.9% | 82.5% | 2.5% |
| bioDBnet | 100.0% | 94.1% | 98.0% | 85.0% | 0.0% |
| clusterProfiler_bitr | 100.0% | 94.1% | 96.9% | 82.5% | 2.5% |
| DAVID | 100.0% | NA | 0.0% | 0.0% | 0.0% |
| Ensembl_BioMart | 100.0% | 90.4% | 86.7% | 80.0% | 2.5% |
| gconvert | 100.0% | 33.3% | 1.0% | 0.0% | 7.5% |
| genekitr_audit_candidates | 100.0% | 83.6% | 99.0% | 77.5% | 2.5% |
| genekitr_audit_strict | 100.0% | 100.0% | 1.0% | 0.0% | 2.5% |
| genekitr_current_all | 100.0% | 83.6% | 99.0% | 77.5% | 2.5% |
| genekitr_current_unique | 100.0% | 97.5% | 39.8% | 0.0% | 100.0% |
| genekitr_legacy_unique | 100.0% | 97.5% | 39.8% | 0.0% | 100.0% |
| genekitr_v2_exact_symbol | 100.0% | 97.5% | 39.8% | 0.0% | 100.0% |
| mygene | 100.0% | 88.2% | 99.0% | 82.5% | 0.0% |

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
| genekitr_current_all | 100.0% | 0.0% | 100.0% |
| genekitr_current_unique | 100.0% | 0.0% | 100.0% |
| genekitr_legacy_unique | 0.0% | NA | 0.0% |
| genekitr_v2_exact_symbol | 100.0% | 0.0% | 100.0% |
| mygene | 100.0% | 0.0% | 100.0% |

## Interpretation limits

- HGNC-approved human records with usable Entrez cross-references only; no mouse, damaged-input or protein benchmark yet.
- Data releases differ across tools; historical aliases may legitimately differ. Disagreements need source-level adjudication.
- Audit strict output is a unique-assignment policy, not an all-candidate retrieval policy; its selected outputs will abstain on ambiguity.
- The current-all profile retrieves candidates and is not expected to optimize unique-assignment metrics.
- Error and unsupported statuses stay visible. They never count as correct negative rejection.
- Artificial negatives are an easy sanity check, not real-world specificity evidence.
- Shared-alias truth is the HGNC candidate association set, not a claim about the user's intended gene.
- Candidate precision/recall use completed calls only; consult completion counts.
- Cluster bootstrap intervals apply to this selected corpus, not all future inputs; they are pointwise exploratory intervals, without multiplicity adjustment.
- The unique-task aggregate equally weights four selected strata, not an observed user-input distribution.
- Discordances are joined to raw outputs in discordance-review.tsv for source-level adjudication.
- Timing is descriptive; cache warmth, network and batching are not standardized.
- No ROC-AUC or PR-AUC is reported without comparable validated confidence scores.
