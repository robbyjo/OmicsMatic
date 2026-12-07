"""Mirror the P076 public BridgePRS example/source archives and fully verify their GCS generations."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import subprocess

from original_install import ARCHIVES, COMMIT, PAPER_SHA, sha

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/bridgeprs/p076-original-v1/"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--prior-receipt", type=Path, help="reuse a completed full-readback receipt for the other release")
    args = ap.parse_args()
    rows = {}
    prior = json.loads(args.prior_receipt.read_bytes())["files"] if args.prior_receipt else {}
    for name, (expected, url) in ARCHIVES.items():
        path = args.inputs / name
        if sha(path) != expected:
            raise ValueError("Input checksum differs: " + name)
        uri = PREFIX + name
        if name in prior:
            saved = prior[name]
            if saved["uri"] != uri or saved["sha256"] != expected or not saved["full_generation_readback_verified"]:
                raise ValueError("Inconsistent prior reference receipt")
            rows[name] = saved
            continue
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
    r = dict(status="PASS", paper_release=PAPER_SHA, november_revision=COMMIT, files=rows, bytes=sum(x["bytes"] for x in rows.values()))
    with args.out.open("x") as f:
        json.dump(r, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
