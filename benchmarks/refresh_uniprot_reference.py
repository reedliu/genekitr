"""Build a reviewed UniProtKB-to-GeneID snapshot from official UniProt records."""
import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import shutil
import tempfile
from urllib.parse import urlencode
from urllib.request import Request, urlopen

from build_entrez_reference import table, write_reference, write_snapshot_version
from run_hgnc_pilot import sha

SPECIES = {
    "hsapiens": ("9606", "P04637", "7157"),
    "mmusculus": ("10090", "P02340", "22059"),
    "rnorvegicus": ("10116", "P10361", "24842"),
    "drerio": ("7955", "P79734", "30590"),
}


def refresh(output, primary, additional):
    if output.exists():
        raise FileExistsError(f"Choose a new snapshot directory: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".uniprot-", dir=output.parent) as temp:
        stage = Path(temp)
        rows = set()
        sources = {}
        mapped = Counter()
        for org, (taxon, accession, target) in SPECIES.items():
            query = urlencode({"query": f"organism_id:{taxon} AND reviewed:true",
                               "format": "tsv", "fields": "accession,xref_geneid"})
            url = "https://rest.uniprot.org/uniprotkb/stream?" + query
            raw = stage / (org + ".tsv")
            request = Request(url, headers={"User-Agent": "Genekitr-annotation-refresh/1"})
            with urlopen(request, timeout=180) as response, raw.open("wb") as handle:
                release = response.headers["X-UniProt-Release"]
                release_date = response.headers["X-UniProt-Release-Date"]
                shutil.copyfileobj(response, handle)
            sources[org] = {"url": url, "taxon": taxon, "sha256": sha(raw),
                            "release": release, "release_date": release_date}
            with raw.open(encoding="utf-8", newline="") as handle:
                data = csv.DictReader(handle, delimiter="\t")
                if data.fieldnames != ["Entry", "GeneID"]:
                    raise ValueError(f"Unexpected UniProt response fields for {org}")
                for record in data:
                    key = record["Entry"]
                    for gene in record["GeneID"].split(";"):
                        if re.fullmatch(r"[0-9]+", gene):
                            rows.add((org, key, gene, "uniprot", "UniProtKB", release))
                            mapped[org] += 1
            if (org, accession, target, "uniprot", "UniProtKB", release) not in rows:
                raise ValueError(f"Missing UniProt mapping control {org} {accession} {target}")
        if len({source["release"] for source in sources.values()}) != 1 or None in {
            source["release"] for source in sources.values()
        }:
            raise ValueError("UniProt release changed during the snapshot build.")
        for path in (primary, additional):
            rows.update(tuple(row.values()) for row in table(path))

        snapshot = stage / "snapshot"
        snapshot.mkdir()
        ref = snapshot / "entrez-reference.tsv.gz"
        write_reference(rows, ref)
        built = datetime.now(timezone.utc)
        checksum = sha(ref)
        manifest = {
            "built_utc": built.isoformat(),
            **write_snapshot_version(ref, built.date().isoformat(), checksum),
            "sources": sources,
            "base_reference_sha256": {"primary": sha(primary), "additional": sha(additional)},
            "reference_sha256": checksum,
            "uniprot_mappings": dict(mapped),
            "reference_rows": len(rows),
        }
        (snapshot / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n",
                                               encoding="utf-8")
        snapshot.rename(output)
    print(output / ref.name)
    print(checksum)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("output", "primary", "additional"):
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    refresh(args.output, args.primary, args.additional)
