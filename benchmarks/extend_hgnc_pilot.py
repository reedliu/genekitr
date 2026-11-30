"""Extend the frozen HGNC pilot using the same input rows and reference targets."""
import concurrent.futures
import json
from pathlib import Path
import shutil
import subprocess
from xml.etree.ElementTree import Element, SubElement, tostring

import requests

from run_hgnc_pilot import ROOT, build, read_table, sha, web_profile, write_table

BASE = ROOT / "benchmarks/results/hgnc-pilot-2026-11-30"
BIO = "https://biodbnet-abcc.ncifcrf.gov/webServices/rest.php/biodbnetRestApi.json"
MART = "https://jun2026.archive.ensembl.org/biomart/martservice"
DAVID = "https://davidbioinformatics.nih.gov/REST"


def biomart(keys, stratum, organism="hsapiens"):
    symbol = "mgi_symbol" if organism == "mmusculus" else "hgnc_symbol"
    field = {"official_symbol": symbol, "ensembl_gene": "ensembl_gene_id"}.get(
        stratum, "external_synonym"
    )
    query = Element("Query", virtualSchemaName="default", formatter="TSV",
                    header="0", completionStamp="1")
    dataset = SubElement(query, "Dataset", name=f"{organism}_gene_ensembl", interface="default")
    SubElement(dataset, "Filter", name=field, value=",".join(keys))
    SubElement(dataset, "Attribute", name=field)
    SubElement(dataset, "Attribute", name="entrezgene_id")
    response = requests.get(MART, params={"query": tostring(query, encoding="unicode")}, timeout=40)
    response.raise_for_status()
    lines = response.text.strip("\n").splitlines()
    if not lines or lines[-1] != "[success]":
        raise ValueError("BioMart did not return its completion stamp")
    pairs = [line.split("\t") for line in lines[:-1]]
    # A synonym filter selects genes. The returned attribute can include
    # additional synonyms for those genes, beyond the requested keys.
    requested = set(keys)
    return [(key, target) for key, target in pairs if target and key in requested], response.text


def biodbnet(keys, stratum, taxon=9606):
    kind = {"official_symbol": "Gene Symbol", "ensembl_gene": "Ensembl Gene ID"}.get(
        stratum, "Gene Symbol and Synonyms"
    )
    response = requests.get(BIO, params={"method": "db2db", "input": kind,
                            "inputValues": ",".join(keys), "outputs": "Gene ID",
                            "taxonId": taxon}, timeout=40)
    response.raise_for_status()
    result = response.json()
    if result.get("Input") != kind or str(result.get("TaxonId")) != str(taxon):
        raise ValueError("bioDBnet did not acknowledge the requested input type and taxon")
    records = [row for key, row in result.items() if key.isdigit()]
    if {row["InputValue"] for row in records} != set(keys):
        raise ValueError("Incomplete bioDBnet response")
    pairs = []
    for row in records:
        if row["outputs"]:
            for target in row["outputs"]["Gene ID"]:
                pairs.append((row["InputValue"], str(target)))
    return pairs, result



def david(keys, stratum, taxon=9606):
    response = requests.put(DAVID + "/convertToDAVIDListJSONLower",
                            json={"taxonid": taxon, "identifiers": "\n".join(keys),
                                  "list_type": 1, "list_name": "public-id-benchmark",
                                  "expression": None, "numeric_namespace": "ENTREZ_GENE_ID"},
                            timeout=40)
    if response.status_code == 404 and response.json().get("detail") == "No data found":
        return [], response.json()
    response.raise_for_status()
    resolved = response.json()
    reported = {row[1] for row in resolved["data"]} | set(resolved["unmapped_user_ids"])
    if (str(resolved["taxon_id"]) != str(taxon) or resolved["columns"][:2] != ["ID Type", "User ID"]
            or reported != set(keys)):
        raise ValueError("Incomplete DAVID response")
    # The upload endpoint places the internal DAVID ID in column three.
    # Convert it explicitly to Entrez instead of assuming numeric IDs coincide.
    by_did = {}
    for row in resolved["data"]:
        if not str(row[2]).isdigit():
            raise ValueError("Unexpected DAVID internal identifier")
        by_did.setdefault(str(row[2]), set()).add(row[1])
    if not by_did:
        return [], resolved
    conversion = requests.put(DAVID + "/convertDIDsTo",
                              json={"dids": ",".join(by_did), "idTypeTo": "ENTREZ_GENE_ID"},
                              timeout=40)
    conversion.raise_for_status()
    converted = conversion.json()
    if converted.get("message") != "convertDIDsTo operation successful":
        raise ValueError("Unconfirmed DAVID conversion")
    pairs = [(key, str(target)) for did, target in converted["data"] if target
             for key in by_did[str(did)]]
    return pairs, {"resolution": resolved, "conversion": converted}


def collect(name, operation, queries, out, batch_size=None):
    predictions, runs, responses = [], [], {}
    batches = []
    for stratum in dict.fromkeys(q["stratum"] for q in queries):
        rows = [q for q in queries if q["stratum"] == stratum]
        size = batch_size or len(rows)
        batches.extend((stratum, f"{stratum}:{start + 1}" if batch_size else stratum,
                        rows[start:start + size]) for start in range(0, len(rows), size))
    for stratum, batch, block in batches:
        lookup = {q["input_id"]: q["query_id"] for q in block}
        try:
            pairs, response = operation(list(lookup), stratum)
            if any(key not in lookup or not target.isdigit() for key, target in pairs):
                raise ValueError("Unexpected response identifier")
            predictions.extend(dict(tool=name, query_id=lookup[key], target_id=target)
                               for key, target in pairs)
            responses[batch] = response
            status, detail = "ok", "complete_response"
        except (requests.RequestException, ValueError, KeyError, TypeError) as error:
            status, detail = "error", type(error).__name__
            responses[batch] = {"error": str(error)}
        runs.extend(dict(tool=name, query_id=q["query_id"], status=status, detail=detail)
                    for q in block)
    write_table(out / (name + "-predictions.tsv"), predictions, ("tool", "query_id", "target_id"))
    write_table(out / (name + "-runs.tsv"), runs, ("tool", "query_id", "status", "detail"))
    (out / (name + "-responses.json")).write_text(json.dumps(responses, indent=2) + "\n")
    print(name, sum(row["status"] == "ok" for row in runs), "completed", flush=True)


def main():
    import argparse
    import datetime
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--base", type=Path, default=BASE,
                        help="Frozen pilot directory containing the inputs and prior profiles")
    parser.add_argument("--holdout", action="store_true",
                        help="Generate new queries excluding reference targets and inputs from --base")
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    base = args.base.resolve()
    cache = ROOT / "benchmarks/cache"
    cache.mkdir(parents=True, exist_ok=True)
    profiles = ["clusterProfiler_bitr", "genekitr_v2_exact_symbol", "genekitr_audit_candidates"]
    if args.holdout:
        queries, manifest = build(cache, out, exclude=base)
        profiles += ["genekitr_legacy_unique", "genekitr_current_unique",
                     "genekitr_audit_strict", "AnnotationDbi"]
    else:
        queries = read_table(base / "queries.tsv")
        for source in (base / "queries.tsv", base / "truth.tsv", *base.glob("*-predictions.tsv"),
                       *base.glob("*-runs.tsv")):
            shutil.copy2(source, out / source.name)
        manifest = {}
    workers = [["Rscript", str(ROOT / "benchmarks/run_mapping_worker.R"),
                profile, str(out), str(ROOT)] for profile in profiles]
    with concurrent.futures.ThreadPoolExecutor() as executor:
        futures = [
            executor.submit(collect, "Ensembl_BioMart", biomart, queries, out),
            executor.submit(collect, "bioDBnet", biodbnet, queries, out),
            executor.submit(collect, "DAVID", david, queries, out),
        ]
        futures.extend(executor.submit(subprocess.run, cmd, check=True, timeout=120)
                       for cmd in workers)
        if args.holdout:
            remote = {name: executor.submit(web_profile, name, queries, out, cache)
                      for name in ("gconvert", "mygene")}
        for future in futures:
            future.result()
    if args.holdout:
        manifest["profiles"].update({name: future.result() for name, future in remote.items()})
    for profile in profiles:
        manifest.setdefault("profiles", {})[profile] = json.loads(
            (out / (profile + "-metadata.json")).read_text()
        )
    original = base / "manifest.json"
    manifest.update({
        "protocol": ("new HGNC inputs and target IDs disjoint from development pilot"
                     if args.holdout else "same frozen HGNC pilot inputs and targets, expanded profiles"),
        "original_manifest_sha256": sha(original),
        "query_sha256": sha(out / "queries.tsv"), "truth_sha256": sha(out / "truth.tsv"),
        "execution_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "Ensembl_BioMart": {"release": 116, "endpoint": MART,
                           "filters": ["hgnc_symbol", "external_synonym", "ensembl_gene_id"]},
        "bioDBnet": {"endpoint": BIO, "database_release": "not reported by the endpoint",
                      "taxon": 9606, "typed_symbol_synonym_and_ensembl": True},
        "DAVID": {"endpoint": DAVID, "database_release": "not reported by the endpoint",
                  "workflow": "web workspace ID resolution, followed by Entrez conversion"},
        "new_mapping_source_sha256": sha(ROOT / "R/genInfo.R"),
    })
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    subprocess.run(["Rscript", str(ROOT / "benchmarks/summarise_mapping_pilot.R"),
                    str(out), str(ROOT)], check=True, timeout=120)


if __name__ == "__main__":
    main()
