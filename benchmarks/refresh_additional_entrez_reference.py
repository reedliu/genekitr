"""Build an Entrez reference for rat and zebrafish from NCBI Gene."""
import argparse
from collections import Counter
from datetime import datetime, timezone
import json
from pathlib import Path
import tempfile

from build_entrez_reference import ncbi_rows, write_reference, write_snapshot_version
from refresh_entrez_reference import NCBI, acquire
from run_hgnc_pilot import sha


SPECIES = {
    "rnorvegicus": ("10116", "ENSRNOG", "Mammalia/Rattus_norvegicus.gene_info.gz",
                    "Tp53", "24842", "ENSRNOG00000010756"),
    "drerio": ("7955", "ENSDARG", "Non-mammalian_vertebrates/Danio_rerio.gene_info.gz",
               "tp53", "30590", "ENSDARG00180036740"),
}


def refresh(output, source_dir=None):
    if output.exists():
        raise FileExistsError(f"Choose a new snapshot directory: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    base_url = NCBI.removesuffix("Mammalia/")
    urls = {Path(entry[2]).name: base_url + entry[2] for entry in SPECIES.values()}
    with tempfile.TemporaryDirectory(prefix=".entrez-additional-", dir=output.parent) as temp:
        stage = Path(temp)
        sources = acquire(stage, source_dir, urls)
        rows = set()
        stats = {}
        for org, (taxon, prefix, source, control, target, stable_id) in SPECIES.items():
            records = set(ncbi_rows(org, taxon, stage / Path(source).name, prefix))
            counts = Counter(record[3] for record in records)
            for kind, key in (("symbol", control), ("ensembl", stable_id), ("entrezid", target)):
                if (org, key, target, kind, "NCBI", target) not in records:
                    raise ValueError(f"Missing {org} reference control for {kind} {key}")
            if not counts["alias"] or any(not row[2] for row in records):
                raise ValueError(f"Invalid or missing annotations for {org}")
            rows.update(records)
            stats.update({f"{org} / NCBI / {kind}": count for kind, count in counts.items()})

        snapshot = stage / "snapshot"
        snapshot.mkdir()
        reference = snapshot / "entrez-reference.tsv.gz"
        write_reference(rows, reference)
        built = datetime.now(timezone.utc)
        checksum = sha(reference)
        manifest = {
            "built_utc": built.isoformat(),
            **write_snapshot_version(reference, built.date().isoformat(), checksum),
            "input_mode": "download" if source_dir is None else "local",
            "taxon_ids": {org: entry[0] for org, entry in SPECIES.items()},
            "sources": sources,
            "reference_sha256": checksum,
            "reference_rows": stats,
        }
        (snapshot / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n",
                                               encoding="utf-8")
        snapshot.rename(output)
    print(output / reference.name)
    print(checksum)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--source-dir", type=Path)
    args = parser.parse_args()
    refresh(args.output, args.source_dir)
