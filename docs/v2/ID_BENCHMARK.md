# ID conversion benchmark protocol

Protocol: hgnc-pilot-v1, frozen before tool execution.
This pilot exercises the evaluation pipeline. It is not a publication-ready
claim that any tool is universally more complete or more accurate.

## Tasks and truth

- Unique: exactly one valid target in the frozen reference.
- Ambiguous: at least two reference-associated targets, without a unique user
  intent. Candidate-set retrieval and unique-assignment safety are separate.
- Negative: no reference target. Current pilot negatives are artificial strings
  verified absent from HGNC, not hard biological negatives.

For the human pilot, HGNC approved entries and their Entrez cross-references
define targets. A current approved symbol takes precedence over a conflicting
historical/alias association. Otherwise all matching previous-symbol and alias
associations are retained. Queries are excluded if any implicated approved HGNC
identity lacks a usable single numeric Entrez cross-reference.

Ensembl gene identifiers are evaluated as exact cross-reference inputs. The
current pilot does not test version suffixes, protein IDs, mouse, Excel damage,
families/complexes with uncurated intent, or arbitrary mixed-namespace batches.

Reference-defined alias associations are not necessarily a unique biological
interpretation. Disagreement with HGNC is a reference disagreement until
independently adjudicated, not automatically proof of a tool defect.

## Predeclared sampling

Deterministic SHA-256 ordering with seed genekitr-hgnc-pilot-v1 selects:

| Stratum | Count |
| --- | ---: |
| Approved symbols | 100 |
| Previous symbols with unique targets | 100 |
| Unique aliases excluding current/previous symbols | 100 |
| Shared aliases | 40 |
| Ensembl gene identifiers with unique targets | 100 |
| Easy artificial negatives | 40 |

Datasets and a manifest are written before executing tools. Samples are not
chosen by how well Genekitr performs. Repeated aliases of the same target share
a cluster ID for unique-task uncertainty estimates.

## Scoring schemas

queries.tsv has query_id, input_id, task, stratum, cluster_id and input_type.
truth.tsv is a long query_id/target_id table; negative queries have no truth row.
Each profile produces:

- predictions: tool, query_id, target_id; zero rows for an empty answer.
- runs: one tool/query row, status ok/error/unsupported, plus an adapter detail.
- provenance: package/database versions or unknown labels, backend fingerprints
  where available, and descriptive elapsed time.

Duplicate target rows count once. Missing run records are schema errors, not
implicit abstention. An incomplete API response is an error. A documented
no-match rejection can be an ok empty result; generic exceptions cannot.

All targets must be in the same Entrez namespace. No benchmark scorer repairs,
normalizes or converts tool outputs using the gold answer.

## Metrics and denominators

| Metric | Denominator |
| --- | --- |
| Completion rate | All queries within the task/stratum |
| Return coverage | Queries with any returned target / all queries |
| Correct unique yield | Exactly one correct target / all unique-task queries |
| Selective accuracy | Correct unique assignments / runs returning one target |
| Wrong unique yield | Wrong single assignments / all unique-task queries |
| Multivalued yield | Runs returning multiple targets / all unique-task queries |
| Exact-set yield | Completed exact target sets / all queries |
| Candidate precision | Micro TP / (TP + FP) among completed calls |
| Candidate recall | Micro TP / (TP + FN) among completed calls |
| Forced uniqueness | Single-target returns / completed ambiguous-task calls |
| False acceptance | Any return / completed negative-task calls |
| Correct rejection yield | Completed empty results / all negative-task queries |

An error never earns correct negative rejection. Candidate and safety metrics
condition on completed calls and must be read alongside completion. Undefined
ratios are NA. Unique, ambiguous and negative tasks are not collapsed into a
single accuracy number.

ROC-AUC/PR-AUC are not computed: the tested profiles do not share comparable,
validated confidence scores. A matching priority or API search score is not a
calibrated conversion probability.

## Profiles

- genekitr_legacy_unique: the locally installed package, actual version recorded
  in metadata. It is not assumed to be the exact 2023 paper release.
- genekitr_current_unique: current development transId(unique=TRUE).
- genekitr_current_all: current development transId(unique=FALSE).
- genekitr_audit_strict: auditId() against Genekitr's annotation cache, NOT the
  HGNC truth table; only its resolved unique assignments are predictions.
- AnnotationDbi: typed lookup using SYMBOL for approved-symbol queries, ALIAS for
  historical/alias queries, ENSEMBL for Ensembl inputs, with all targets retained.
- gconvert: human convert API, target ENTREZGENE_ACC, all returned targets.
- mygene: v3 batch query for human, symbol/alias or ensembl.gene scopes, requesting
  Entrez targets. Its search score is not used as a confidence score.

These are several profiles of shared tool families, not seven independent
algorithms. Some profiles optimize unique assignments and others retrieve
candidate sets. They should not be ranked without considering task and policy.

## Uncertainty and paired comparisons

compareIdMappings() reports the A-minus-B difference in unique correct yield.
Paired cluster bootstrap resamples target-gene clusters with all their queries,
2,000 replicates, fixed seed 20261130, percentile 95% intervals. Errors and
unsupported runs remain failures in the end-to-end yield denominator.

Intervals describe this reference-defined corpus, not universal performance.
They are exploratory pointwise intervals without multiplicity adjustment; a
publication analysis must predefine primary comparisons and its inferential family.
The unique-task aggregate gives equal weight to four sampled strata, not measured
user traffic.
A later publication benchmark should group related ambiguity components where
needed, define the intended user input distribution, separate development and
held-out genes, and adjudicate discordances without tool labels.

## Reproducibility and limitations

The manifest records HGNC source SHA-256 and HTTP version metadata. Original
HGNC downloads and worker logs are cached locally under benchmarks/cache and
excluded from Git. Freeze and archive these sources for a publication release;
the URL alone does not guarantee that older contents remain downloadable.

Parsed predictions, explicit statuses, raw web responses, and summary tables
are archived in the result directory. Rerunning summaries uses those frozen
outputs and does not query services again.

Reference and tool databases have different ages, and their underlying sources
overlap. These confound performance interpretation. Record them rather than
attributing every disagreement to an algorithm. The pilot is exploratory and
must not be reused as an untouched final test set after tuning rules on it.

Timing includes different batching, network and cache conditions. No speed
superiority claim is justified from these descriptive times.

## Run

From a repository checkout with the existing R dependencies, devtools, jsonlite
and org.Hs.eg.db installed:

~~~sh
python3 benchmarks/run_hgnc_pilot.py --output benchmarks/results/my-new-pilot
~~~

Existing result manifests are not overwritten. To recompute scores offline:

~~~sh
Rscript benchmarks/summarise_mapping_pilot.R benchmarks/results/my-new-pilot .
~~~

See the generated REPORT.md, metrics.tsv, per-query.tsv,
paired-yield-differences.tsv, discordance-review.tsv and manifest.json. No best-tool label is generated.


## Expanded human comparison and target-disjoint evaluation

The expanded benchmark runs the development set and a second set of 480 inputs.
The second set excludes all case-folded input strings and reference Entrez targets
used by the development set. Both use the same HGNC snapshot and the same sampling
quotas. This evaluates transfer to other genes within that reference source.

The comparison includes the following additional profiles.

- Ensembl BioMart release 116, queried directly through the archive used by
  biomaRt. The filters are HGNC symbol, external synonym and Ensembl gene ID.
  The synonym filter selects genes, so the adapter retains only requested synonym
  values in the resulting annotations.
- bioDBnet uses Gene Symbol, Gene Symbol and Synonyms, and Ensembl Gene ID, with
  taxon 9606 and Gene ID as the output.
- DAVID uses its public web workspace to resolve input identifiers for taxon 9606
  and converts the resulting internal DAVID IDs to Entrez in a second request.
- clusterProfiler bitr and AnnotationDbi use the same human OrgDb. Their
  per-query predictions agreed in both datasets.
- The updated Genekitr unique policy prefers a matching symbol supported by
  HGNC and a unique Entrez target in the existing annotation cache. The rule was
  developed using the first dataset. The previous unique policy shares the
  cache and is replayed with the archived genInfo implementation in the second
  dataset.
- The audit candidate profile outputs all preferred candidates, retaining sets
  for unresolved ties. The strict profile outputs unique assignments only.

On the 400 unique-target inputs in the second set, the updated unique mapping
returned 386 single targets, of which 383 agreed with the reference. The
previous policy agreed on 382 of 386. The paired difference in correct yield
was +0.25 percentage points with a pointwise 95% bootstrap interval of 0.00 to
+0.75 percentage points. This is a one-query gain. The strict audit profile
correctly resolved all 376 of its accepted inputs. The two policies expose
different operating points for the user.

On 40 shared aliases in the second set, the audit candidate profile achieved
97.7% candidate recall, 81.0% candidate precision and 60.0% exact-set yield.
BioMart achieved 72.5% exact-set yield on those inputs. Different annotation
sources and date ranges require source-level adjudication when results disagree.
Selective accuracy is conditional on a single returned target, and the unique
task aggregate equally weights four reference-defined strata.

Replay the comparison with Python requests and the R dependencies documented above.

~~~sh
python3 benchmarks/extend_hgnc_pilot.py benchmarks/results/my-expanded
python3 benchmarks/extend_hgnc_pilot.py --holdout benchmarks/results/my-holdout
~~~

The archived reports and per-profile responses are available for the
[expanded development set](../../benchmarks/results/hgnc-expanded-2026-11-30/REPORT.md)
and the [target-disjoint set](../../benchmarks/results/hgnc-holdout-2026-11-30/REPORT.md).

## Mouse reference and replay

Prepare the mouse input with `benchmarks/prepare_mgi_pilot.py` and the frozen
MGI Gene Model Coordinate and Marker List 1 reports. Their URLs and checksums
are recorded in the result manifest. The parser uses GRCm39 mouse gene models
and MGI's explicit successor for withdrawn gene symbols. Run
`benchmarks/run_mapping_worker.R` with `mmusculus` as the fourth argument for
each local profile, and `benchmarks/run_mgi_web_profiles.py` for the web tools.
The local fallback uses `org.Mm.eg.db`. The mouse [data and results](../../benchmarks/results/mgi-pilot-2026-11-30/REPORT.md)
include source fingerprints and the completion status of each tool call.
