"""Recover or register the four immutable LDheatmap HapMap example objects."""
import argparse
import hashlib
import json
import subprocess
import urllib.request
from pathlib import Path

COMMIT = "d65416cb9839252cd8bdcc72e47d465d7736e755"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/ldheatmap/cran-1.0-6/"
HASHES = {
    "CEUSNP.rda": "b72024214a9faaef836da0e25457f6558a5cb1c289d905961ea529b772381afa",
    "CEUDist.rda": "87808316632ccd933bf257b1365ac2597d6a49bda758590493a7c03cd7219149",
    "CHBJPTSNP.rda": "d261c65aea599468250c43cc95de65d473da06f58290a2f75aa4fb3aa0bf84a9",
    "CHBJPTDist.rda": "3170ab885c9721d67bbb7cfd13ace761a493b09a58c89bf4a697c2d9ed554449",
}


def checked(payload, digest):
    if hashlib.sha256(payload).hexdigest() != digest:
        raise ValueError("Unexpected reference bytes")
    return payload


def register(out, receipt):
    out.mkdir(mode=0o700)
    objects = []
    for name, digest in HASHES.items():
        source = f"https://raw.githubusercontent.com/cran/LDheatmap/{COMMIT}/data/{name}"
        with urllib.request.urlopen(source, timeout=30) as f:
            payload = checked(f.read(), digest)
        path = out / name
        path.write_bytes(payload)
        uri = PREFIX + name
        args = ["gcloud", "storage", "objects", "describe", uri, "--format=json"]
        probe = subprocess.run(args, capture_output=True)
        if probe.returncode:
            if b"not found" not in probe.stderr.lower() and b"404" not in probe.stderr:
                raise RuntimeError(probe.stderr.decode(errors="replace"))
            subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(path), uri], check=True)
        metadata = json.loads(subprocess.check_output(args))
        generation = str(metadata["generation"])
        restored = checked(subprocess.check_output(["gcloud", "storage", "cat", uri+"#"+generation]), digest)
        if restored != payload or int(metadata["size"]) != len(payload):
            raise ValueError("Generation readback differs from the release")
        objects.append(dict(name=name, source=source, uri=uri, generation=generation, bytes=len(payload),
                            sha256=digest, crc32c=metadata.get("crc32c_hash") or metadata["crc32c"],
                            md5=metadata.get("md5_hash") or metadata["md5Hash"], complete_readback=True))
    with receipt.open("x") as stream:
        json.dump(dict(release="1.0-6", commit=COMMIT, objects=objects), stream, indent=2)
        stream.write("\n")


def restore(out, receipt):
    records = json.loads(receipt.read_bytes())["objects"]
    if {r["name"] for r in records} != HASHES.keys() or len(records) != len(HASHES):
        raise ValueError("Unexpected reference manifest")
    out.mkdir(mode=0o700)
    for r in records:
        name = r["name"]
        if r["uri"] != PREFIX+name or r["sha256"] != HASHES[name]:
            raise ValueError("The reference identity differs")
        data = subprocess.check_output(["gcloud", "storage", "cat", r["uri"]+"#"+str(r["generation"])])
        (out/name).write_bytes(checked(data, HASHES[name]))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action", choices=["register","restore"])
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--receipt", type=Path, required=True)
    a = p.parse_args()
    (register if a.action=="register" else restore)(a.out,a.receipt)
