"""Freeze a mouse benchmark from official MGI reports before querying tools."""
import argparse
import csv
import gzip
import json
from collections import defaultdict
from pathlib import Path

from run_hgnc_pilot import FIELDS, read_table, sample, sha, write_table

MODEL = "MGI_Gene_Model_Coord.rpt"
MARKERS = "MRK_List1.rpt.gz"
SOURCE = "https://www.informatics.jax.org/downloads/reports/"
SEED = "genekitr-mgi-pilot-v1"


def read_mgi(cache):
    model_ids = defaultdict(set)
    ensembl_ids = defaultdict(set)
    with (cache / MODEL).open(encoding="utf-8", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        next(rows)
        for row in rows:
            if len(row) < 11 or row[1] != "Gene" or row[4] != "GRCm39":
                continue
            model_ids[row[0]].update(value for value in row[5].split("|") if value.isdigit())
            for value in row[10].split("|"):
                if value.startswith("ENSMUSG"):
                    ensembl_ids[value].add(row[0])

    official, aliases, previous = (defaultdict(set) for _ in range(3))
    current = set()
    with gzip.open(cache / MARKERS, mode="rt", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
            symbol = row["Marker Symbol"]
            if row["Marker Type"] != "Gene" or not symbol:
                continue
            if row["Status"] == "O":
                identity = row["MGI Accession ID"]
                current.add(identity)
                official[symbol].add(identity)
                for token in row["Marker Synonyms (pipe-separated)"].split("|"):
                    if token:
                        aliases[token].add(identity)
            elif row["Status"] == "W":
                successor = row["Current MGI Accession ID (if withdrawn)"]
                if successor.startswith("MGI:"):
                    previous[symbol].add(successor)

    return model_ids, ensembl_ids, official, aliases, previous, current


def build(cache, output, exclude=None):
    model_ids, ensembl_ids, official, aliases, previous, current = read_mgi(cache)

    def targets(identities):
        if any(identity not in current or len(model_ids[identity]) != 1
               for identity in identities):
            return []
        return sorted({next(iter(model_ids[identity])) for identity in identities})

    def eligible(mapping, category, excluded=()):
        result = {}
        for token, identities in mapping.items():
            if token in excluded or token != token.strip():
                continue
            ids = targets(identities)
            if (len(ids) == 1 if category == "unique" else len(ids) > 1):
                result[token] = ids
        return result

    previous_or_alias = {token: aliases.get(token, set()) | previous.get(token, set())
                         for token in aliases.keys() | previous.keys()}
    pools = [
        ("official_symbol", "symbol", eligible(official, "unique"), 100),
        ("previous_symbol", "symbol",
         eligible({token: previous_or_alias[token] for token in previous}, "unique", official), 100),
        ("unique_alias", "symbol", eligible(aliases, "unique", official.keys() | previous.keys()), 100),
        ("shared_alias", "symbol", eligible(previous_or_alias, "ambiguous", official), 40),
        ("ensembl_gene", "ensembl", eligible(ensembl_ids, "unique"), 100),
    ]
    seed = SEED
    if exclude is not None:
        seed += "-holdout"
        excluded_inputs = {row["input_id"].casefold() for row in read_table(exclude / "queries.tsv")}
        excluded_genes = {row["target_id"] for row in read_table(exclude / "truth.tsv")}
        pools = [
            (stratum, kind, {token: ids for token, ids in pool.items()
                             if token.casefold() not in excluded_inputs
                             and excluded_genes.isdisjoint(ids)}, count)
            for stratum, kind, pool, count in pools
        ]
    queries, truth = [], []
    for stratum, kind, pool, count in pools:
        if len(pool) < count:
            raise ValueError(f"Insufficient candidates for {stratum}: {len(pool)}")
        for token in sample(pool, count, seed + "-" + stratum):
            qid = f"q{len(queries) + 1:04d}"
            ids = pool[token]
            queries.append(dict(query_id=qid, input_id=token, input_type=kind, stratum=stratum,
                                task="unique" if len(ids) == 1 else "ambiguous",
                                cluster_id="targets:" + "|".join(ids)))
            truth.extend(dict(query_id=qid, target_id=target) for target in ids)
    for index in range(40):
        prefix = "GENEKITR_MGI_HOLDOUT" if exclude is not None else "GENEKITR_MGI"
        token = f"{prefix}_NO_MATCH_{index:04d}"
        assert all(token not in dataset for dataset in (official, previous, aliases, ensembl_ids))
        queries.append(dict(query_id=f"q{len(queries) + 1:04d}", input_id=token, task="negative",
                            input_type="symbol", stratum="artificial_negative", cluster_id=token))
    output.mkdir(parents=True, exist_ok=False)
    write_table(output / "queries.tsv", queries, FIELDS)
    write_table(output / "truth.tsv", truth, ("query_id", "target_id"))
    sources = [{"url": SOURCE + name, "sha256": sha(cache / name)} for name in (MODEL, MARKERS)]
    for source, name in zip(sources, ("MGI_Gene_Model_Coord.headers.json",
                                      "MRK_List1.rpt.gz.headers.json")):
        if (cache / name).exists():
            headers = json.loads((cache / name).read_text())
            source["last_modified"] = next((value for key, value in headers.items()
                                            if key.lower() == "last-modified"), None)
    manifest = dict(
        species="Mus musculus", assembly="GRCm39", seed=seed, sources=sources,
        excluded_truth_sha256=sha(exclude / "truth.tsv") if exclude is not None else None,
        strata={stratum: count for stratum, _, _, count in pools} | {"artificial_negative": 40},
        target_policy="Current MGI Gene records with one Entrez ID per implicated identity. "
                      "Current symbols take precedence. Withdrawn symbols use their explicit successors. "
                      "Previous symbols and homonymous aliases are combined before determining uniqueness.",
        query_sha256=sha(output / "queries.tsv"), truth_sha256=sha(output / "truth.tsv"),
    )
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--exclude", type=Path)
    args = parser.parse_args()
    build(args.cache, args.output, args.exclude)
