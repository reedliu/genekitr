"""Build a frozen two-species Entrez reference from nomenclature and NCBI records."""
import argparse
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import io
import json
from pathlib import Path
import re


def table(path):
    open_table = gzip.open if path.suffix == ".gz" else open
    with open_table(path, "rt", encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_snapshot_version(output, snapshot_date, sha256):
    version = sha256[:12]
    checksum = hashlib.md5(output.read_bytes()).hexdigest()
    with output.with_name(output.name + ".version.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["date", "version", "md5"])
        writer.writerow([snapshot_date, version, checksum])
    return {"snapshot_date": snapshot_date, "reference_version": version}


def reference_row(org, key, target, kind, source, record):
    if key and key != "-" and key == key.strip() and not any(c in key for c in "\t\n\r"):
        return (org, key, target if re.fullmatch(r"[0-9]+", target) else "",
                kind, source, record)
    return None


def ncbi_rows(org, taxon, path, prefix):
    for row in table(path):
        if row["#tax_id"] != taxon:
            continue
        target = row["GeneID"]
        terms = [(target, "entrezid"), (row["Symbol"], "symbol")]
        terms.extend((alias, "alias") for alias in row["Synonyms"].split("|"))
        terms.extend((xref.removeprefix("Ensembl:"), "ensembl")
                     for xref in row["dbXrefs"].split("|")
                     if re.fullmatch(rf"Ensembl:{prefix}[0-9]+", xref))
        for key, kind in terms:
            record = reference_row(org, key, target, kind, "NCBI", target)
            if record is not None:
                yield record


def write_reference(rows, output):
    with output.open("xb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as stream:
        with io.TextIOWrapper(stream, encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(("organism", "key", "entrezid", "kind", "source", "record"))
            writer.writerows(sorted(rows))


def build(hgnc, mgi, human, mouse, output):
    rows = set()

    def add(org, key, target, kind, source, record):
        row = reference_row(org, key, target, kind, source, record)
        if row is not None:
            rows.add(row)

    for row in table(hgnc):
        if row["status"] != "Approved":
            continue
        fields = {"symbol": "symbol", "previous": "prev_symbol",
                  "alias": "alias_symbol", "ensembl": "ensembl_gene_id"}
        for kind, field in fields.items():
            for key in row[field].split("|"):
                add("hsapiens", key, row["entrez_id"], kind, "HGNC", row["hgnc_id"])
    for row in table(mgi):
        add("mmusculus", row["key"], row["entrezid"], row["kind"], "MGI", row["mgi_id"])
    for org, taxon, path, prefix in (
        ("hsapiens", "9606", human, "ENSG"), ("mmusculus", "10090", mouse, "ENSMUSG"),
    ):
        rows.update(ncbi_rows(org, taxon, path, prefix))

    write_reference(rows, output)
    payload = {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
               for path in (hgnc, mgi, human, mouse, output)}
    output.with_suffix(output.suffix + ".json").write_text(json.dumps(payload, indent=2) + "\n")
    return write_snapshot_version(output, datetime.now(timezone.utc).date().isoformat(),
                                  payload[output.name])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("hgnc", "mgi", "human", "mouse", "output"):
        parser.add_argument(name, type=Path)
    build(**vars(parser.parse_args()))
