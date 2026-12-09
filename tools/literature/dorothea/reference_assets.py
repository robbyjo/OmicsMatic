#!/usr/bin/env python3
"""Fetch, privately archive, or restore exact DoRothEA Bioconductor 1.16.0 human resources."""
import argparse
import hashlib
import json
import os
import subprocess
import tempfile
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

COMMIT = "2ec02fd85a92889706e8aba38a6d7c28f10aeac5"
BASE = f"https://raw.githubusercontent.com/bioc/dorothea/{COMMIT}/"
BUCKET = "gs://fhs-data"
PREFIX = BUCKET + "/joehanes/omicsmatic/references/dorothea/human-bioc-1.16.0-2ec02fd85a92/"
# Filename, original path (empty for the two canonical exports), size, sha256, original Git blob.
ASSETS = [
    ("dorothea_hs.rda", "data/dorothea_hs.rda", 894668, "fd7512dd18f0efcf01be210b652472bf750d70da5c91af12dab455919033f9b0", "75c9c0b6f9e9cfc6c34f86e2e0bf0b055ce1d9d9"),
    ("dorothea_hs_pancancer.rda", "data/dorothea_hs_pancancer.rda", 469992, "e6ade834782802de1505fa0b3df95c5679c3f261e041de8ac1f4855594c0a780", "f0289d0126281d7d64e04889149d3dc674cabc7e"),
    ("human-global.tsv", "", 7572741, "fdfc5928e0b46d8e0b28f77ce71796117234f912cd94eeb8d852ae674fca9d4f", ""),
    ("human-pancancer.tsv", "", 3504817, "f5b2151fcad41e9dbc9cf058c999d1c60a6a2b75ce2a33f0101964c58948cb52", ""),
    ("upstream-README.md", "README.md", 4625, "95d056f28b9ca3cbb6c9b9c812d8387e25a087c2bfdee986764bf5fe13b9639d", ""),
    ("upstream-LICENSE", "LICENSE", 35149, "3972dc9744f6499f0f9b2dbf76696f2ae7ad8af9b23dde66d6af86c9dfb36986", ""),
    ("upstream-DESCRIPTION", "DESCRIPTION", 2105, "e1d8302aad1a73ed3b92f5fefe06ec5d07f2ea7b3a99071bec93b4a491bf29ba", ""),
]


def check(data, asset):
    name, _, size, digest, blob = asset
    if len(data) != size or hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"Wrong byte length or SHA-256 for {name}")
    if blob and hashlib.sha1(f"blob {size}\0".encode() + data).hexdigest() != blob:
        raise ValueError(f"Wrong upstream Git blob for {name}")


def save(path, data):
    if path.is_symlink():
        raise ValueError(f"Refusing symbolic link: {path}")
    if path.exists():
        if path.read_bytes() != data:
            raise ValueError(f"Different destination exists: {path}")
        return
    # Link a completed private file into place, preserving concurrent downloads.
    with tempfile.NamedTemporaryFile(dir=path.parent) as scratch:
        scratch.write(data)
        scratch.flush()
        try:
            os.link(scratch.name, path)
        except FileExistsError:
            if path.read_bytes() != data:
                raise


def fetch(directory):
    for asset in ASSETS:
        name, source = asset[:2]
        if not source:
            continue
        dest = directory / name
        if dest.exists():
            check(dest.read_bytes(), asset)
            continue
        with urllib.request.urlopen(BASE + source, timeout=90) as response:
            data = response.read()
        check(data, asset)
        save(dest, data)
    with tempfile.TemporaryDirectory(dir=directory) as temp:
        subprocess.run(["Rscript", "--vanilla", str(Path(__file__).with_name("reference_export.R")),
                        str(directory), temp], check=True)
        for asset in ASSETS:
            if asset[1]:
                continue
            data = (Path(temp) / asset[0]).read_bytes()
            check(data, asset)
            save(directory / asset[0], data)


def gcloud(*args):
    return subprocess.check_output(["gcloud", "storage", *args])


def check_acl(entries):
    if any(entry.get("entity") in {"allUsers", "allAuthenticatedUsers"} for entry in entries):
        raise ValueError("Full academic data require a private object and bucket")


def check_bucket():
    info = json.loads(gcloud("buckets", "describe", BUCKET, "--format=json"))
    check_acl(info.get("acl", []))
    check_acl(info.get("default_acl", []))
    policy = json.loads(gcloud("buckets", "get-iam-policy", BUCKET, "--format=json"))
    if any(member in {"allUsers", "allAuthenticatedUsers"} for binding in policy.get("bindings", [])
           for member in binding.get("members", [])):
        raise ValueError("Public bucket IAM binding prevents private academic archiving")


def archive_one(directory, asset):
    name, source, size, digest, blob = asset
    uri = PREFIX + name
    data = (directory / name).read_bytes()
    check(data, asset)
    # Create only. A preexisting generation must pass the same complete readback.
    cp = subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0",
                         str(directory / name), uri], capture_output=True, text=True)
    if cp.returncode and "412" not in cp.stderr:
        raise RuntimeError(f"Could not create {uri}: {cp.stderr.strip()}")
    obj = json.loads(gcloud("objects", "describe", uri, "--format=json"))
    check_acl(obj.get("acl", []))
    generation = str(obj["generation"])
    if int(obj["size"]) != size or not generation.isdecimal():
        raise ValueError(f"Unexpected object metadata for {name}")
    if gcloud("cat", uri + "#" + generation) != data:
        raise ValueError(f"Complete GCS generation differs for {name}")
    return dict(name=name, origin=BASE + source if source else "reference_export.R",
                git_blob=blob or None, bytes=size, sha256=digest, uri=uri, generation=generation,
                crc32c=obj["crc32c_hash"], full_readback_verified=True)


def archive(directory, manifest):
    check_bucket()
    with ThreadPoolExecutor(max_workers=3) as pool:
        objects = list(pool.map(lambda asset: archive_one(directory, asset), ASSETS))
    evidence = dict(package="dorothea", version="1.16.0", bioconductor="3.19", commit=COMMIT,
                    data_use="Academic only for the full data; see upstream-README.md.",
                    bucket_public_iam_and_acl_checked=True, objects=objects)
    save(manifest, (json.dumps(evidence, indent=2) + "\n").encode())


def restore(directory, manifest):
    evidence = json.loads(manifest.read_text())
    if evidence["commit"] != COMMIT:
        raise ValueError("Manifest source commit mismatch")
    objects = evidence["objects"]
    if [entry["name"] for entry in objects] != [asset[0] for asset in ASSETS]:
        raise ValueError("Wrong reference bundle")
    for asset, entry in zip(ASSETS, objects):
        name, _, size, digest, _ = asset
        if (entry["uri"], entry["bytes"], entry["sha256"]) != (PREFIX + name, size, digest):
            raise ValueError(f"Unexpected location or digest for {name}")
        generation = entry["generation"]
        if not generation.isdecimal():
            raise ValueError(f"Invalid generation for {name}")
        data = gcloud("cat", entry["uri"] + "#" + generation)
        check(data, asset)
        save(directory / name, data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("fetch", "archive", "restore"))
    parser.add_argument("directory", type=Path)
    parser.add_argument("--manifest", type=Path)
    args = parser.parse_args()
    os.umask(0o077)
    args.directory.mkdir(exist_ok=True, parents=True)
    if args.action == "fetch":
        fetch(args.directory)
    elif args.manifest is None:
        parser.error("archive and restore require --manifest")
    elif args.action == "archive":
        archive(args.directory, args.manifest)
    else:
        restore(args.directory, args.manifest)
