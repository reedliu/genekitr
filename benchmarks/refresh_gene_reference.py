"""Add NCBI gene details and Ensembl coordinates to the four-species reference."""
import argparse
from collections import defaultdict
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import shutil
import tempfile
from urllib.parse import urlencode
from urllib.request import urlopen

from build_entrez_reference import table, write_snapshot_version
from refresh_entrez_reference import acquire
from run_hgnc_pilot import sha

TAXA = {"hsapiens": "9606", "mmusculus": "10090", "rnorvegicus": "10116", "drerio": "7955"}
ATTRS = ("ensembl_gene_id", "entrezgene_id", "chromosome_name", "start_position",
         "end_position", "strand", "gene_biotype")
FIELDS = ("organism", "entrezid", "ensembl", "gene_name", "chr", "start", "end",
          "strand", "gene_biotype", "ncbi_alias", "omim", "hgnc_id")


def ensembl_release():
    with urlopen("https://rest.ensembl.org/info/data?content-type=application/json",
                 timeout=40) as response:
        release, = json.load(response)["releases"]
    return release


def ensembl_coordinates(org):
    query = (
        '<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1" completionStamp="1">'
        f'<Dataset name="{org}_gene_ensembl" interface="default">'
        '<Filter name="with_entrezgene" excluded="0"/>'
        + "".join(f'<Attribute name="{name}"/>' for name in ATTRS) + '</Dataset></Query>'
    )
    url = "https://www.ensembl.org/biomart/martservice?" + urlencode({"query": query})
    with urlopen(url, timeout=180) as response:
        data = response.read()
    lines = data.decode("utf-8").splitlines()
    if not lines or lines[-1] != "[success]":
        raise ValueError(f"BioMart returned an incomplete result for {org}.")
    coords = defaultdict(list)
    for stable, entrez, chrom, start, end, strand, biotype in csv.reader(lines[:-1], delimiter="\t"):
        if not entrez.isdecimal() or not stable or not start.isdecimal() or not end.isdecimal():
            raise ValueError(f"Invalid BioMart row for {org}.")
        if int(start) > int(end) or strand not in ("1", "-1"):
            raise ValueError(f"Invalid BioMart coordinates for {org}.")
        coords[entrez].append((stable, chrom, start, end, strand, biotype))
    if not coords:
        raise ValueError(f"BioMart returned no coordinates for {org}.")
    return coords, {"url": url, "sha256": hashlib.sha256(data).hexdigest(),
                    "genes_with_coordinates": len(coords)}


def gene_rows(path, org, coordinates):
    for record in table(path):
        if record["#tax_id"] != TAXA[org]:
            continue
        entrez = record["GeneID"]
        aliases = "; ".join(x for x in record["Synonyms"].split("|") if x not in ("", "-"))
        crossrefs = record["dbXrefs"].split("|")
        omim = "; ".join(x.removeprefix("MIM:") for x in crossrefs if x.startswith("MIM:"))
        hgnc = "; ".join(x.removeprefix("HGNC:") for x in crossrefs if x.startswith("HGNC:"))
        refs = coordinates.get(entrez, [("", "", "", "", "", record["type_of_gene"])])
        for stable, chrom, start, end, strand, biotype in refs:
            yield (org, entrez, stable, record["description"], chrom, start, end,
                   strand, biotype, aliases, omim, hgnc)


def supplement_ensembl_links(snapshot, pairs, release, manifest):
    ref = snapshot / "entrez-reference.tsv.gz"
    names = ("organism", "key", "entrezid", "kind", "source", "record")
    linked = set()
    for row in table(ref):
        if row["kind"] == "ensembl" and row["entrezid"]:
            linked.add((row["organism"], row["key"]))
    new_links = sorted(
        (org, key, next(iter(genes)), "ensembl", "Ensembl", str(release))
        for (org, key), genes in pairs.items() if len(genes) == 1 and (org, key) not in linked
    )
    manifest["biomart_only_ensembl_links"] = len(new_links)
    if not new_links:
        return
    updated = ref.with_name(".updated.tsv.gz")
    with updated.open("xb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as stream:
        with io.TextIOWrapper(stream, encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(names)
            writer.writerows(tuple(row[name] for name in names) for row in table(ref))
            writer.writerows(new_links)
    updated.replace(ref)
    manifest["reference_sha256"] = sha(ref)
    manifest.update(write_snapshot_version(ref, manifest["snapshot_date"], manifest["reference_sha256"]))
    manifest["reference_rows"] += len(new_links)


def refresh(output, uniprot, primary, additional):
    if output.exists():
        raise FileExistsError(f"Choose a new snapshot directory: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    names = dict(zip(TAXA, ("Homo_sapiens", "Mus_musculus", "Rattus_norvegicus", "Danio_rerio")))
    with tempfile.TemporaryDirectory(prefix=".gene-info-", dir=output.parent) as temp:
        stage = Path(temp)
        manifest = json.loads((uniprot / "manifest.json").read_text(encoding="utf-8"))
        inputs = {}
        for source in (primary, additional):
            metadata = json.loads((source / "manifest.json").read_text(encoding="utf-8"))
            inputs.update({key: value for key, value in metadata["sources"].items()
                           if key.endswith(".gene_info.gz")})
        acquire(stage, None, {key: value["url"] for key, value in inputs.items()})
        if any(sha(stage / key) != value["sha256"] for key, value in inputs.items()):
            raise ValueError("NCBI Gene changed during the snapshot build. Rebuild the input references.")
        release = ensembl_release()
        snapshot = stage / "snapshot"
        shutil.copytree(uniprot, snapshot)
        info = snapshot / "gene-info.tsv.gz"
        ensembl = {}
        pairs = defaultdict(set)
        with info.open("xb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as stream:
            with io.TextIOWrapper(stream, encoding="utf-8", newline="") as handle:
                writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
                writer.writerow(FIELDS)
                for org, name in names.items():
                    coordinates, provenance = ensembl_coordinates(org)
                    rows = set(gene_rows(stage / f"{name}.gene_info.gz", org, coordinates))
                    if not rows or not any(row[2] for row in rows):
                        raise ValueError(f"Missing gene annotations for {org}.")
                    writer.writerows(sorted(rows))
                    for _, gene, stable, *_ in rows:
                        if stable:
                            pairs[(org, stable)].add(gene)
                    ensembl[org] = {**provenance, "records": len(rows)}
        if ensembl_release() != release:
            raise ValueError("Ensembl changed releases during the snapshot build.")
        manifest["gene_info_sha256"] = sha(info)
        manifest["gene_info_sources"] = {"ncbi_gene": inputs, "ensembl_release": release,
                                         "biomart": ensembl}
        supplement_ensembl_links(snapshot, pairs, release, manifest)
        (snapshot / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        snapshot.rename(output)
    print(output / info.name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("output", "uniprot", "primary", "additional"):
        parser.add_argument(field, type=Path)
    refresh(**vars(parser.parse_args()))
