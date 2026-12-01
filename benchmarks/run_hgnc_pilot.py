#!/usr/bin/env python3
"""Freeze an HGNC-defined pilot and execute explicitly labelled mapping profiles."""
import argparse
import csv
import datetime as dt
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time
import urllib.request
import urllib.parse
from collections import defaultdict

ROOT = Path(__file__).resolve().parents[1]
URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
SEED = "genekitr-hgnc-pilot-v1"
FIELDS = ("query_id", "input_id", "task", "stratum", "cluster_id", "input_type")

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def write_table(path, rows, fields):
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

def read_table(path):
    with open(path, encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def sample(values, count, seed=SEED):
    return sorted(values, key=lambda s: hashlib.sha256((seed + "\0" + s).encode()).hexdigest())[:count]

def build(cache, out, exclude=None):
    raw = cache / "hgnc_complete_set.txt"
    headers_path = cache / "hgnc_headers.json"
    if not raw.exists():
        with urllib.request.urlopen(URL, timeout=90) as r:
            raw.write_bytes(r.read())
            headers_path.write_text(json.dumps(dict(r.headers), indent=2))
    rows = read_table(raw)
    approved = [r for r in rows if r["status"] == "Approved"]
    # Retain missing-target identities until eligibility checks, so a partial
    # cross-reference cannot turn a genuinely ambiguous input into a unique one.
    by_hgnc = {r["hgnc_id"]: r for r in approved}
    formal = defaultdict(set)
    alias = defaultdict(set)
    previous = set()
    ensembl = defaultdict(set)
    for r in approved:
        formal[r["symbol"]].add(r["hgnc_id"])
        for field in ("alias_symbol", "prev_symbol"):
            for token in filter(None, r[field].split("|")):
                alias[token].add(r["hgnc_id"])
                if field == "prev_symbol":
                    previous.add(token)
        for token in filter(None, r["ensembl_gene_id"].split("|")):
            ensembl[token].add(r["hgnc_id"])
    def targets(identities):
        vals = [by_hgnc[h]["entrez_id"] for h in identities]
        if not vals or not all(v.isdigit() for v in vals):
            return None
        return sorted(set(vals))
    gold = {}
    for token in set(formal) | set(alias):
        gold[token] = targets(formal.get(token) or alias[token])
    pools = [
        ("official_symbol", "symbol", {x: gold[x] for x in formal if gold[x] and len(gold[x]) == 1}, 100),
        ("previous_symbol", "symbol", {x: gold[x] for x in previous if x not in formal and gold.get(x) and len(gold[x]) == 1}, 100),
        ("unique_alias", "symbol", {x: gold[x] for x in alias if x not in formal and x not in previous and gold[x] and len(gold[x]) == 1}, 100),
        ("shared_alias", "symbol", {x: gold[x] for x in alias if x not in formal and gold[x] and len(gold[x]) > 1}, 40),
        ("ensembl_gene", "ensembl", {x: targets(h) for x,h in ensembl.items() if targets(h) and len(targets(h)) == 1}, 100),
    ]
    seed = SEED
    if exclude is not None:
        used_targets = {row["target_id"] for row in read_table(exclude / "truth.tsv")}
        used_inputs = {row["input_id"].casefold() for row in read_table(exclude / "queries.tsv")}
        seed += "-holdout"
        pools = [
            (stratum, kind, {key: ids for key, ids in pool.items()
                             if key.casefold() not in used_inputs and not used_targets.intersection(ids)}, n)
            for stratum, kind, pool, n in pools
        ]
    queries, truth = [], []
    for stratum, kind, pool, n in pools:
        if len(pool) < n:
            raise ValueError(f'Insufficient eligible inputs for {stratum}: {len(pool)}')
        for value in sample(pool, n, seed):
            ts = pool[value]
            qid = "q%04d" % (len(queries) + 1)
            queries.append(dict(query_id=qid, input_id=value,
                                task="unique" if len(ts) == 1 else "ambiguous",
                                stratum=stratum, cluster_id="targets:" + "|".join(ts),
                                input_type=kind))
            truth.extend(dict(query_id=qid, target_id=t) for t in ts)
    # These are easy artificial negatives absent from this frozen reference,
    # not a claim that a real-world clinical identifier is biologically invalid.
    known = set(formal) | set(alias) | set(ensembl)
    for i in range(40):
        prefix = "GENEKITR_HOLDOUT" if exclude is not None else "GENEKITR_BENCH"
        value = "%s_NO_MATCH_%04d" % (prefix, i)
        assert value not in known
        qid = "q%04d" % (len(queries) + 1)
        queries.append(dict(query_id=qid, input_id=value, task="negative",
                            stratum="artificial_negative", cluster_id="negative:%d" % i,
                            input_type="symbol"))
    write_table(out / "queries.tsv", queries, FIELDS)
    write_table(out / "truth.tsv", truth, ("query_id", "target_id"))
    manifest = dict(protocol_version="hgnc-pilot-v1", seed=seed,
                    excluded_truth_sha256=sha(exclude / "truth.tsv") if exclude is not None else None,
                    target_namespace="NCBI Entrez Gene ID", species="Homo sapiens",
                    reference_source=URL, reference_sha256=sha(raw),
                    reference_headers=json.loads(headers_path.read_text()),
                    reference_approved_records=len(approved), n_queries=len(queries),
                    query_sha256=sha(out/"queries.tsv"), truth_sha256=sha(out/"truth.tsv"),
                    task_scope="Reference associations, not inferred user intent.",
                    negative_scope="Easy artificial strings absent from the HGNC snapshot.",
                    reference_missing_target_rule="Exclude queries if any implicated approved HGNC identity lacks one numeric Entrez cross-reference.",
                    selection="Deterministic hash order; no performance-based case selection.",
                    preparation_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                    profiles={}, status="pilot; not a validated superiority claim",
                    source_fingerprints={str(p.relative_to(ROOT)):sha(p) for p in
                      [ROOT/"R/auditId.R",ROOT/"R/transID.R",ROOT/"R/genInfo.R",
                       ROOT/"R/scoreIdMappings.R",ROOT/"benchmarks/run_mapping_worker.R"]})
    # Freeze dataset and protocol before any tool is queried.
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False))
    return queries, manifest

def web_profile(name, queries, out, cache, organism="hsapiens", taxon=9606, batch_size=None):
    predictions, runs, raw_responses = [], [], []
    started = time.monotonic()
    batches = []
    for stratum in sorted(set(q["stratum"] for q in queries)):
        rows = [q for q in queries if q["stratum"] == stratum]
        size = batch_size or len(rows)
        batches.extend((stratum, rows[start:start + size]) for start in range(0, len(rows), size))
    for stratum, block in batches:
        lookup = {q["input_id"]: q["query_id"] for q in block}
        try:
            if name == "gconvert":
                payload = dict(organism=organism, target="ENTREZGENE_ACC",
                               query=[q["input_id"] for q in block])
                req = urllib.request.Request(
                    "https://biit.cs.ut.ee/gprofiler/api/convert/convert/",
                    data=json.dumps(payload).encode(),
                    headers={"Content-Type":"application/json", "User-Agent":"genekitr-benchmark/1"})
            else:
                scope = "ensembl.gene" if block[0]["input_type"] == "ensembl" else "symbol,alias"
                payload = dict(q=",".join(q["input_id"] for q in block),
                               scopes=scope, species=str(taxon), fields="entrezgene", size="1000")
                req = urllib.request.Request("https://mygene.info/v3/query",
                    data=urllib.parse.urlencode(payload).encode(),
                    headers={"User-Agent":"genekitr-benchmark/1"})
            with urllib.request.urlopen(req, timeout=60) as r:
                body = r.read()
                parsed = json.loads(body)
            raw_responses.append(dict(stratum=stratum, response=parsed))
            records = parsed["result"] if name == "gconvert" else parsed
            if not isinstance(records,list):
                raise ValueError("Unexpected response schema")
            seen = set()
            current = []
            for row in records:
                incoming = row.get("incoming") if name == "gconvert" else row.get("query")
                if incoming not in lookup:
                    raise ValueError("Response contains an unknown input")
                seen.add(incoming)
                target = row.get("converted") if name == "gconvert" else row.get("entrezgene")
                if target not in (None, "None", "", "NA", "nan"):
                    values = target if isinstance(target,list) else [target]
                    for val in values:
                        if not str(val).isdigit():
                            raise ValueError("Non-numeric target identifier")
                        current.append(dict(tool=name, query_id=lookup[incoming], target_id=str(val)))
            if seen != set(lookup):
                raise ValueError("Incomplete API response; missing inputs are not counted as no-match")
            predictions.extend(current)
            runs.extend(dict(tool=name,query_id=q["query_id"],status="ok",detail="complete_response") for q in block)
        except Exception as e:
            raw_responses.append(dict(stratum=stratum,error_type=type(e).__name__,error=str(e)))
            runs.extend(dict(tool=name,query_id=q["query_id"],status="error",detail=type(e).__name__) for q in block)
    raw_path=out/(name+"-responses.json")
    raw_path.write_text(json.dumps(raw_responses,ensure_ascii=False,indent=2))
    write_table(out/(name+"-predictions.tsv"),predictions,("tool","query_id","target_id"))
    write_table(out/(name+"-runs.tsv"),runs,("tool","query_id","status","detail"))
    return dict(api_version="v3" if name=="mygene" else "convert API",
                database_release="unknown; response archived",
                elapsed_seconds=time.monotonic()-started,raw_sha256=sha(raw_path),
                n_errors=sum(r["status"]=="error" for r in runs))

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("--output",default="benchmarks/results/hgnc-pilot-2026-11-30")
    args=parser.parse_args()
    out=(ROOT/args.output).resolve()
    cache=ROOT/"benchmarks/cache"
    cache.mkdir(parents=True,exist_ok=True)
    out.mkdir(parents=True,exist_ok=True)
    # Refuse accidental overwrite of a frozen result.
    if (out/"manifest.json").exists():
        raise SystemExit("Output already frozen; choose a new --output directory.")
    queries,manifest=build(cache,out)
    print("Frozen",len(queries),"queries before tool execution.",flush=True)
    env=dict(os.environ,LC_ALL="en_US.UTF-8",LANG="en_US.UTF-8")
    profiles=["genekitr_legacy_unique","genekitr_current_unique",
              "genekitr_current_all","genekitr_audit_strict","AnnotationDbi"]
    for profile in profiles:
        started=time.monotonic()
        log=cache/(profile+".log")
        with log.open("w") as f:
            try:
                result=subprocess.run(["Rscript",str(ROOT/"benchmarks/run_mapping_worker.R"),
                                       profile,str(out),str(ROOT)],
                                      stdout=f,stderr=subprocess.STDOUT,env=env,timeout=300)
                if result.returncode != 0: raise RuntimeError("worker_failed")
                meta=json.loads((out/(profile+"-metadata.json")).read_text())
            except Exception as e:
                write_table(out/(profile+"-predictions.tsv"),[],("tool","query_id","target_id"))
                write_table(out/(profile+"-runs.tsv"),
                            [dict(tool=profile,query_id=q["query_id"],status="error",detail=type(e).__name__) for q in queries],
                            ("tool","query_id","status","detail"))
                meta=dict(worker_status="failed",error_type=type(e).__name__)
        meta["process_elapsed_seconds"]=time.monotonic()-started
        manifest["profiles"][profile]=meta
        print("Finished",profile,flush=True)
    for profile in ("gconvert","mygene"):
        manifest["profiles"][profile]=web_profile(profile,queries,out,cache)
        print("Finished",profile,flush=True)
    annotations = [m.get("annotation_md5_after") for m in manifest["profiles"].values()
                   if m.get("annotation_md5_after")]
    warnings = []
    for name,m in manifest["profiles"].items():
        if m.get("annotation_md5_before") != m.get("annotation_md5_after"):
            warnings.append(name + ": annotation cache changed during execution")
    if annotations and any(a != annotations[0] for a in annotations[1:]):
        warnings.append("Genekitr profiles did not share identical annotation cache fingerprints")
    manifest["comparability_warnings"] = warnings
    manifest["execution_utc"]=dt.datetime.now(dt.timezone.utc).isoformat()
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2,ensure_ascii=False))
    subprocess.run(["Rscript",str(ROOT/"benchmarks/summarise_mapping_pilot.R"),str(out),str(ROOT)],
                   check=True,env=env)
    print("Results:",out.relative_to(ROOT),flush=True)

if __name__=="__main__":
    main()
