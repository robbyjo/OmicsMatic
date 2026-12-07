"""Verify the original Polioudakis fetal cell metadata, cluster summary, and public comparison metadata."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import subprocess

ARCHIVES = {
    "original-cell-labels.csv": [
        "c27b934cad2ecc5a461b5503385445ef8208321586a26d31c94c93080ef2b58f",
        "https://ars.els-cdn.com/content/image/1-s2.0-S0896627319305616-mmc4.csv"
    ],
    "original-clusters.xlsx": [
        "bfd5778a54807a395aea6b4e6b881c5158dcdc25c1d023693e09666f155b9dcb",
        "https://ars.els-cdn.com/content/image/1-s2.0-S0896627319305616-mmc5.xlsx"
    ],
    "meta.tsv": [
        "7ee1d10d3219695c48cf0a17b98c534b9bfc7bb36be285aa538b732f34ad71e4",
        "https://cells.ucsc.edu/dev-ctx-meta-atlas/meta.tsv"
    ]
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/magma-celltyping/fetal-source-v1/"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    rows = {}
    for name, (expected, url) in ARCHIVES.items():
        path = args.inputs / name
        if sha(path) != expected:
            raise ValueError("Input checksum differs: " + name)
        uri = PREFIX + name
        upload = subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(path), uri],
                                text=True, capture_output=True)
        if upload.returncode and not any(k in upload.stderr for k in ("412", "conditionNotMet", "precondition")):
            raise RuntimeError(upload.stderr)
        raw = subprocess.check_output(["gcloud", "storage", "objects", "describe", uri, "--format=json"])
        info = json.loads(raw)
        gen = str(info["generation"])
        crc = info.get("crc32c_hash", info.get("crc32c"))
        md5 = base64.b64encode(hashlib.md5(path.read_bytes()).digest()).decode()
        if str(info["size"]) != str(path.stat().st_size) or info.get("md5_hash", info.get("md5Hash")) != md5 or not crc:
            raise ValueError("GCS metadata mismatch: " + name)
        with subprocess.Popen(["gcloud", "storage", "cat", uri + "#" + gen], stdout=subprocess.PIPE) as cp:
            got = hashlib.file_digest(cp.stdout, "sha256").hexdigest()
            if cp.wait() != 0 or got != expected:
                raise ValueError("Generation payload checksum mismatch: " + name)
        rows[name] = dict(source=url, uri=uri, generation=gen, bytes=path.stat().st_size, sha256=expected,
                          md5_base64=md5, crc32c=crc, full_generation_readback_verified=True,
                          restore=["gcloud", "storage", "cp", uri+"#"+gen, name])
    r = dict(status="PASS", files=rows, bytes=sum(x["bytes"] for x in rows.values()))
    with args.out.open("x") as f:
        json.dump(r, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
