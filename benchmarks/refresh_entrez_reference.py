"""Build a validated Genekitr Entrez snapshot from public source files."""
import argparse
from collections import Counter
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil
import tempfile
from urllib.request import Request, urlopen

from build_entrez_reference import build as build_entrez, table
from build_mouse_reference import build as build_mouse
from prepare_mgi_pilot import MARKERS, MODEL, SOURCE
from run_hgnc_pilot import URL, sha

NCBI = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/"
HUMAN = "Homo_sapiens.gene_info.gz"
MOUSE = "Mus_musculus.gene_info.gz"
HGNC = "hgnc_complete_set.txt"
INPUTS = {HGNC: URL, MODEL: SOURCE + MODEL, MARKERS: SOURCE + MARKERS,
          HUMAN: NCBI + HUMAN, MOUSE: NCBI + MOUSE}


def acquire(directory, source_dir, inputs=INPUTS):
    metadata = {}
    for name, url in inputs.items():
        path = directory / name
        headers = {}
        if source_dir is None:
            request = Request(url, headers={"User-Agent": "Genekitr-annotation-refresh/1"})
            with urlopen(request, timeout=120) as response, path.open("wb") as dest:
                shutil.copyfileobj(response, dest)
                headers = {key: response.headers[key] for key in ("Last-Modified", "ETag")
                           if key in response.headers}
        else:
            shutil.copyfile(source_dir / name, path)
        metadata[name] = {"url": url, "bytes": path.stat().st_size, "sha256": sha(path), **headers}
    return metadata


def validate(reference):
    kinds = {"symbol", "previous", "alias", "ensembl", "entrezid"}
    expected_sources = {"hsapiens": {"HGNC", "NCBI"}, "mmusculus": {"MGI", "NCBI"}}
    controls = {
        ("hsapiens", "TP53", "7157", "HGNC"),
        ("mmusculus", "Trp53", "22059", "MGI"),
    }
    counts = Counter()
    fields = ("organism", "key", "entrezid", "kind", "source", "record")
    for row in table(reference):
        org, key, target, kind, source, record = (row[field] for field in fields)
        if (tuple(row) != fields or not key or not record or kind not in kinds
                or source not in expected_sources.get(org, set())
                or (target and not target.isascii()) or (target and not target.isdecimal())):
            raise ValueError("Invalid generated Entrez reference row")
        counts[org, source, kind] += 1
        if kind == "symbol":
            controls.discard((org, key, target, source))
    if controls or any(
        not counts[org, source, kind]
        for org, sources in expected_sources.items()
        for source in sources
        for kind in (kinds - ({"previous"} if source == "NCBI" else {"entrezid"}))
    ):
        raise ValueError("The generated snapshot lacks a required annotation group or control")
    return {" / ".join(key): count for key, count in sorted(counts.items())}


def refresh(output, source_dir):
    if output.exists():
        raise FileExistsError(f"Choose a new snapshot directory: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".entrez-build-", dir=output.parent) as temp:
        staging = Path(temp)
        inputs = staging / "sources"
        inputs.mkdir()
        metadata = acquire(inputs, source_dir)
        snapshot = staging / "snapshot"
        snapshot.mkdir()
        mouse = staging / "mouse-entrez.tsv.gz"
        reference = snapshot / "entrez-reference.tsv.gz"
        build_mouse(inputs, mouse)
        version = build_entrez(inputs / HGNC, mouse, inputs / HUMAN, inputs / MOUSE, reference)
        manifest = {
            "built_utc": datetime.now(timezone.utc).isoformat(),
            **version,
            "input_mode": "download" if source_dir is None else "local",
            "assemblies": {"hsapiens": "GRCh38", "mmusculus": "GRCm39"},
            "sources": metadata,
            "reference_sha256": sha(reference),
            "reference_rows": validate(reference),
        }
        (snapshot / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        snapshot.rename(output)
    print(output / reference.name)
    print(manifest["reference_sha256"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New directory for the validated reference")
    parser.add_argument("--source-dir", type=Path, help="Use locally archived copies of the five official files")
    args = parser.parse_args()
    refresh(args.output, args.source_dir)
