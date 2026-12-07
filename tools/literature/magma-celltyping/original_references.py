"""Verify generation-pinned public inputs for the MAGMA.Celltyping 2.0.15 study and example."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import subprocess

ARCHIVES = {
    "MAGMA_Celltyping-4e6725fe1a13a2f92836401139d9b013bc0a09f6.tar.gz": [
        "428be56b446a857d6e811563612a1530c5dfa805cb957290f74ef2144b565125",
        "https://codeload.github.com/neurogenomics/MAGMA_Celltyping/tar.gz/4e6725fe1a13a2f92836401139d9b013bc0a09f6"
    ],
    "EWCE_1.16.0.tar.gz": [
        "bd2869452e42d1401c2a8e56ede3aa72eecfeeeb88a6c9832dae1232aa916b45",
        "https://bioconductor.posit.co/packages/3.21/bioc/src/contrib/EWCE_1.16.0.tar.gz"
    ],
    "ctd-EH5376.rda": [
        "9445fd10e40aa0faa39ad87602b031579a1b8d9891b9c6d46617c45d43071298",
        "https://mghp.osn.xsede.org/bir190004-bucket01/ExperimentHub/ewceData/ctd.rda"
    ],
    "ctd_AIBS.rds": [
        "cae94e055531f33c1361531bab2fb0c8975a8c99ccf4c68bf7ea0f652e853c74",
        "https://github.com/neurogenomics/MAGMA_Celltyping/releases/download/v2.0.8/ctd_AIBS.rds"
    ],
    "ctd_Zeisel2015.rds": [
        "ce9406dfb26134ca2ec37094422d78eda02a48f12b097f32e2d51bc215e3bcdf",
        "https://github.com/neurogenomics/MAGMA_Celltyping/releases/download/v2.0.8/ctd_Zeisel2015.rds"
    ]
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/magma-celltyping/original-v1/"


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
