# Supplementing human Entrez conversion with OrgDb

The optional OrgDb lookup uses `org.Hs.eg.db` 3.23.1 when Genekitr returns
no Entrez ID. The lookup records the source and package version. Unique
mode reports supplemental ties in the audit and leaves them unresolved.

| Human data | Correct before | Correct with OrgDb | Accuracy among unique returns with OrgDb |
| --- | ---: | ---: | ---: |
| Expanded development set | 382/400 (95.5%) | 392/400 (98.0%) | 392/395 (99.24%) |
| Target-disjoint set | 383/400 (95.75%) | 392/400 (98.0%) | 392/395 (99.24%) |

The evaluation retained every existing target on both 480-query sets. All
19 additional targets agreed with the reference. Three discordant unique
assignments remain in each set. The additional predictions include historical
symbols such as `TRNAQ42P` and approved symbols such as `TIFAB-AS1`.

Both sets use the frozen HGNC reference from the [expanded comparison](../hgnc-expanded-2026-11-30/REPORT.md)
and [target-disjoint evaluation](../hgnc-holdout-2026-11-30/REPORT.md).
Coverage on the target-disjoint set is a retrospective result because its
misses had been reviewed when choosing OrgDb as the supplemental source.
The source and the scoring reference may share cross-references. Confirm the
gain on new inputs before using this result for a comparative accuracy claim.

The per-query predictions, audit statuses, and source metadata accompany the
metrics in `expanded/` and `holdout/`. To rerun using the original annotation
snapshot and the recorded OrgDb version, run the following from the repository
root, substituting `expanded` for `holdout` to reproduce the other comparison.

~~~sh
baseline=benchmarks/results/hgnc-holdout-2026-11-30
run=benchmarks/cache/orgdb-holdout
mkdir -p "$run"
cp "$baseline/queries.tsv" "$run/queries.tsv"
Rscript benchmarks/run_mapping_worker.R genekitr_v2_orgdb "$run" .
Rscript benchmarks/summarise_orgdb_supplement.R "$baseline" "$run" "$run/summary"
~~~
