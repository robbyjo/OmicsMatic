"""Restore the dated public yeast controls, verify every original file and optionally archive them to GCS."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tarfile
import urllib.request


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--gcs", help="optional exact GCS object to create; use a new .tar.gz name")
    parser.add_argument("--receipt", type=Path, required=True)
    args = parser.parse_args()
    if args.receipt.exists():
        raise ValueError("Choose a new receipt path")
    source = Path(__file__).with_name("runtime_yeast_inputs.json")
    rows = json.loads(source.read_text())
    macs = json.loads(source.with_name("runtime_lock.json").read_text())["distributions"][-1]
    rows.append({"file": macs["url"].rsplit("/", 1)[1], "url": macs["url"],
                 "bytes": 702066, "sha256": macs["sha256"]})
    args.out.mkdir(exist_ok=True, parents=True)
    for row in rows:
        path = args.out / row["file"]
        if not path.exists():
            with urllib.request.urlopen(row["url"], timeout=150) as reader, path.open("xb") as writer:
                shutil.copyfileobj(reader, writer)
        with path.open("rb") as reader:
            if path.stat().st_size != row["bytes"] or hashlib.file_digest(reader, "sha256").hexdigest() != row["sha256"]:
                raise ValueError(f"Reference mismatch: {path}. Reacquire that file.")
    receipt = {"status": "PASS", "study": "SRR1822137, budding yeast", "release": "MACS3 3.0.3", "members": rows}
    if args.gcs:
        if not re.fullmatch(r"gs://[A-Za-z0-9._/-]+\.tar\.gz", args.gcs):
            raise ValueError("--gcs must be an unversioned GCS .tar.gz object URI")
        bundle = args.out / args.gcs.rsplit("/", 1)[1]
        with bundle.open("xb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", filename="", mtime=0, compresslevel=1) as compressed:
            with tarfile.open(fileobj=compressed, mode="w", format=tarfile.USTAR_FORMAT) as tar:
                for row in sorted(rows, key=lambda item: item["file"]):
                    info = tarfile.TarInfo(row["file"])
                    info.size = row["bytes"]
                    with (args.out / info.name).open("rb") as reader:
                        tar.addfile(info, reader)
        subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", bundle, args.gcs], check=True)
        described = json.loads(subprocess.check_output(
            ["gcloud", "storage", "objects", "describe", args.gcs, "--format=json"], text=True))
        generation = str(described["generation"])
        versioned = args.gcs + "#" + generation
        count = 0
        remote_sha = hashlib.sha256()
        with subprocess.Popen(["gcloud", "storage", "cat", versioned], stdout=subprocess.PIPE) as reader:
            for block in iter(lambda: reader.stdout.read(1024 * 1024), b""):
                remote_sha.update(block)
                count += len(block)
            if reader.wait():
                raise RuntimeError("GCS generation readback failed")
        with bundle.open("rb") as reader:
            local_sha = hashlib.file_digest(reader, "sha256").hexdigest()
        if count != bundle.stat().st_size or remote_sha.hexdigest() != local_sha:
            raise ValueError("The exact generation differs from the local archive")
        receipt["archive"] = {"uri": args.gcs, "generation": generation, "bytes": count,
                              "sha256": local_sha, "complete_generation_readback": True,
                              "restore": ["gcloud", "storage", "cp", versioned, "."]}
    args.receipt.write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
