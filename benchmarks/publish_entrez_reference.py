"""Publish and verify a Genekitr reference before advancing the OSS index."""
import argparse
import csv
from datetime import date
import hashlib
import json
import os
from pathlib import Path
from urllib.request import Request, urlopen


def release_index(snapshot):
    manifest = json.loads((snapshot / "manifest.json").read_text(encoding="utf-8"))
    ref = (snapshot / "entrez-reference.tsv.gz").read_bytes()
    with (snapshot / "entrez-reference.tsv.gz.version.tsv").open(encoding="utf-8") as handle:
        version, = csv.DictReader(handle, delimiter="\t")
    index = {"date": manifest["snapshot_date"], "version": manifest["reference_version"],
             "sha256": hashlib.sha256(ref).hexdigest()}
    if (date.fromisoformat(index["date"]).isoformat() != index["date"]
            or index["version"] != index["sha256"][:12]
            or index["sha256"] != manifest["reference_sha256"]
            or version != {"date": index["date"], "version": index["version"],
                           "md5": hashlib.md5(ref).hexdigest()}):
        raise ValueError("Reference and version records do not match.")
    if "gene_info_sha256" in manifest:
        checksum = hashlib.sha256((snapshot / "gene-info.tsv.gz").read_bytes()).hexdigest()
        if checksum != manifest["gene_info_sha256"]:
            raise ValueError("Gene annotation checksum failed.")
        index["gene_info_sha256"] = checksum
    return index


def public_read(domain, key):
    request = Request(f"{domain}/{key}", headers={"Cache-Control": "no-cache"})
    with urlopen(request, timeout=60) as response:
        return response.read()


def publish(snapshot, prefix, bucket, read_public):
    index = release_index(snapshot)
    release = f"{prefix}/releases/{index['date']}-{index['version']}"
    files = [
        ("entrez-reference.tsv.gz", "application/gzip"),
        ("entrez-reference.tsv.gz.version.tsv", "text/tab-separated-values"),
        ("manifest.json", "application/json"),
    ]
    shared = index.get("gene_info_sha256")
    if prefix.endswith("/genes") != bool(shared):
        raise ValueError("The shared genes prefix requires a complete gene annotation bundle.")
    if shared:
        release += "-" + shared[:12]
        files.append(("gene-info.tsv.gz", "application/gzip"))
    for name, content_type in files:
        key = f"{release}/{name}"
        data = (snapshot / name).read_bytes()
        try:
            bucket.put_object(key, data, headers={
                "Content-Type": content_type,
                "Cache-Control": "public, max-age=86400",
                "x-oss-forbid-overwrite": "true",
            })
        except Exception as error:
            if getattr(error, "code", None) != "FileAlreadyExists":
                raise
        stored = read_public(key)
        if name == "manifest.json":
            stored_metadata = json.loads(stored)
            valid = (stored_metadata["snapshot_date"] == index["date"]
                     and stored_metadata["reference_version"] == index["version"]
                     and stored_metadata["reference_sha256"] == index["sha256"]
                     and stored_metadata.get("gene_info_sha256") == shared)
        else:
            valid = stored == data
        if not valid:
            raise ValueError(f"Public readback did not match {key}")

    latest = f"{prefix}/latest.json"
    index_bytes = (json.dumps(index, indent=2) + "\n").encode("utf-8")
    bucket.put_object(latest, index_bytes, headers={
        "Content-Type": "application/json",
        "Cache-Control": "no-cache, max-age=0",
    })
    if read_public(latest) != index_bytes:
        raise ValueError("Public index did not reflect the published version.")
    print(f"Published {latest} for {index['date']} version {index['version']}")


if __name__ == "__main__":
    import oss2

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("prefix", choices=[
        "info/gene/v2/staging", "info/gene/v2", "info/gene/v2/staging/additional-species",
        "info/gene/v2/staging/uniprot", "info/gene/v2/staging/genes", "info/gene/v2/genes"
    ])
    args = parser.parse_args()
    credentials = oss2.StsAuth(
        os.environ["ALIBABA_CLOUD_ACCESS_KEY_ID"],
        os.environ["ALIBABA_CLOUD_ACCESS_KEY_SECRET"],
        os.environ["ALIBABA_CLOUD_SECURITY_TOKEN"],
    )
    bucket = oss2.Bucket(credentials, "https://oss-cn-shenzhen.aliyuncs.com", "genekitr-china")
    publish(args.snapshot, args.prefix, bucket,
            lambda key: public_read("https://genekitr-china.oss-accelerate.aliyuncs.com", key))
