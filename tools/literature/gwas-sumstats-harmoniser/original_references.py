#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Publish or restore the pinned inter-build chain and the original miniature reference."""
import argparse
from base64 import b64encode
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
from urllib.request import urlopen

COMMIT = "9151eef7e99cba7b30393ba98a2b0781979e3876"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/gwas-sumstats-harmoniser/official-test-v1.1.12/"
CHAIN = "hg19ToHg38.over.chain.gz"
URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/" + CHAIN
FIXTURES = [f"homo_sapiens-chr{chrom}.{suffix}" for chrom in ("1", "22") for suffix in ("vcf.gz", "vcf.gz.tbi", "parquet")]


def compute(stream):
    sha = hashlib.sha256()
    md5 = hashlib.md5()
    size = 0
    for chunk in iter(lambda: stream.read(1024 * 1024), b""):
        sha.update(chunk)
        md5.update(chunk)
        size += len(chunk)
    return [sha.hexdigest(), b64encode(md5.digest()).decode(), size]


def publish(path, url):
    with path.open("rb") as stream:
        values = compute(stream)
    with urlopen(url, timeout=60) as stream:
        if compute(stream) != values:
            raise ValueError("Local reference differs from source " + url)
    uri = PREFIX + path.name
    cp = subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),uri], capture_output=True)
    if cp.returncode and b"412" not in cp.stderr + cp.stdout:
        raise RuntimeError(cp.stderr.decode())
    info = json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    pinned = uri + "#" + str(info["generation"])
    if int(info["size"]) != values[2] or info.get("md5_hash") != values[1]:
        raise ValueError("Object metadata differs for " + uri)
    with subprocess.Popen(["gcloud","storage","cat",pinned], stdout=subprocess.PIPE) as cat:
        actual = compute(cat.stdout)
        if cat.wait() or actual != values:
            raise ValueError("Generation readback differs for " + pinned)
    return dict(name=path.name, source=url, generation_uri=pinned, bytes=values[2], sha256=values[0],
                md5_base64=values[1], crc32c_base64=info["crc32c_hash"], full_readback=True)


def restore(receipt, dest):
    dest.mkdir(exist_ok=False, parents=True)
    for item in json.loads(receipt.read_text())["objects"]:
        name = item["name"]
        if name not in FIXTURES + [CHAIN] or item["generation_uri"].split("#")[0] != PREFIX + name:
            raise ValueError("Unexpected reference name or URI")
        with tempfile.NamedTemporaryFile(dir=dest, delete=False) as tmp:
            pending = Path(tmp.name)
        try:
            subprocess.run(["gcloud","storage","cp",item["generation_uri"],str(pending)], check=True)
            with pending.open("rb") as stream:
                if compute(stream) != [item["sha256"], item["md5_base64"], item["bytes"]]:
                    raise ValueError("Restored bytes differ for " + name)
            pending.rename(dest / name)
        finally:
            pending.unlink(missing_ok=True)


def main():
    p = argparse.ArgumentParser(__doc__)
    subs = p.add_subparsers(dest="command", required=True)
    pub = subs.add_parser("publish")
    pub.add_argument("source", type=Path)
    pub.add_argument("chain", type=Path)
    pub.add_argument("receipt", type=Path)
    rest = subs.add_parser("restore")
    rest.add_argument("receipt", type=Path)
    rest.add_argument("directory", type=Path)
    a = p.parse_args()
    if a.command == "restore":
        restore(a.receipt, a.directory)
        return
    objs = [publish(a.source / "test_data" / name,
                    "https://raw.githubusercontent.com/gwas-catalog/sumstats-harmoniser/" + COMMIT + "/test_data/" + name)
            for name in FIXTURES]
    if a.chain.name != CHAIN:
        raise ValueError("Supply the UCSC " + CHAIN + " chain")
    objs.append(publish(a.chain, URL))
    a.receipt.write_text(json.dumps(dict(source_commit=COMMIT, objects=objs), indent=2) + "\n")


if __name__ == "__main__":
    main()
