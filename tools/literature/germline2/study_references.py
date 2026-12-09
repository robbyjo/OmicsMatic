"""Freeze and fully read back P078 published reference objects.

Prior immutable ancIBD generations are reused. Only the figure workbook and
seven-row chromosome 20 example require new storage.
"""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess


BASE = "gs://fhs-data/joehanes/omicsmatic/references/germline2/P078-v1/"
UPLOAD = {
    "P078-ED2.xlsx": (
        "https://pmc-oa-opendata.s3.amazonaws.com/PMC10786714.1/41588_2023_1582_MOESM9_ESM.xlsx",
        49477,
        "13782df6778ac0116aaa46e95b9806598c2ab3a6f9f20876694caec70f7191ae",
    ),
    "reported-chr20.tsv": (
        "https://raw.githubusercontent.com/hringbauer/ancIBD/a8e0e9b0b476666f30b6884975859dc079a07287/docs/test/example_hazelton.ch20.tsv",
        743,
        "b7f4d8446a20af69d51fe49492c88c0731e74ec85de32217cd0132cf0e5878e2",
    ),
}
RENAMES = {
    "41588_2023_1582_MOESM1_ESM.pdf": "supplement.pdf",
    "41588_2023_1582_MOESM4_ESM.xlsx": "P078-samples.xlsx",
}


def measure(stream):
    size = 0
    digest = hashlib.sha256()
    for chunk in iter(lambda: stream.read(1 << 20), b""):
        size += len(chunk)
        digest.update(chunk)
    return size, digest.hexdigest()


def verify(record, path):
    expected = int(record["bytes"]), record["sha256"]
    with path.open("rb") as stream:
        if measure(stream) != expected:
            raise ValueError("Source checksum failed: " + path.name)
    location = record["uri"] + "#" + str(record["generation"])
    with subprocess.Popen(
        ["gcloud", "storage", "cat", location], stdout=subprocess.PIPE
    ) as run:
        restored = measure(run.stdout)
        if run.wait() or restored != expected:
            raise ValueError("GCS generation checksum failed: " + location)
    return dict(
        record,
        local_name=path.name,
        restore=["gcloud", "storage", "cp", location, path.name],
        full_generation_readback_verified=True,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("refs", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    records = []
    for manifest in sorted(args.refs.glob("*.json")):
        for r in json.loads(manifest.read_text()).get("objects", []):
            filename = r["uri"].split("/")[-1]
            path = args.refs / RENAMES.get(filename, filename)
            if path.is_file():
                records.append(verify(r, path))
    for name, (source, size, digest) in UPLOAD.items():
        path = args.refs / name
        with path.open("rb") as stream:
            if measure(stream) != (size, digest):
                raise ValueError("Unexpected upstream bytes for " + name)
        uri = BASE + name
        cmd = ["gcloud", "storage", "objects", "describe", uri, "--format=json"]
        result = subprocess.run(cmd, capture_output=True, text=True)
        if result.returncode:
            subprocess.run(
                ["gcloud", "storage", "cp", "--if-generation-match=0", str(path), uri],
                check=True,
            )
            result = subprocess.run(cmd, capture_output=True, text=True, check=True)
        meta = json.loads(result.stdout)
        r = {
            "source": source,
            "uri": uri,
            "generation": str(meta["generation"]),
            "bytes": size,
            "sha256": digest,
            "gcs_crc32c": meta.get("crc32c_hash", meta.get("crc32c")),
        }
        records.append(verify(r, path))
    with args.output.open("x") as out:
        json.dump({"paper": "P078", "objects": records}, out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
