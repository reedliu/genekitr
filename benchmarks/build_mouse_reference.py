"""Build an offline Genekitr mouse reference from official MGI reports."""
import argparse
import csv
import gzip
import io
import json
from pathlib import Path

from prepare_mgi_pilot import MARKERS, MODEL, SOURCE, read_mgi
from run_hgnc_pilot import sha


def build(cache, output):
    model, ensembl, official, aliases, previous, current = read_mgi(cache)
    tables = {"ensembl": ensembl, "symbol": official, "alias": aliases, "previous": previous}
    with output.open("xb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as stream:
        with io.TextIOWrapper(stream, encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["key", "entrezid", "kind", "mgi_id"])
            for kind, table in tables.items():
                for key, ids in sorted(table.items()):
                    if key != key.strip() or any(ch in key for ch in '\t\r\n"'):
                        continue
                    for identity in sorted(ids & current):
                        targets = model[identity]
                        if targets:
                            for target in sorted(targets):
                                writer.writerow([key, target, kind, identity])
                        else:
                            # Retain evidence for identities without an Entrez target.
                            writer.writerow([key, "", kind, identity])
    metadata = {
        "organism": "Mus musculus",
        "assembly": "GRCm39",
        "sources": [{"url": SOURCE + name, "sha256": sha(cache / name)}
                    for name in (MODEL, MARKERS)],
        "reference_sha256": sha(output),
    }
    output.with_suffix(output.suffix + ".json").write_text(json.dumps(metadata, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    build(args.cache, args.output)
