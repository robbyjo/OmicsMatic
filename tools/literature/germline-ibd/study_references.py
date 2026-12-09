"""Restore and verify the published P078 input generations used for classic GERMLINE."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess


def checksum(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def restore(record, destination):
    name = record["local_name"]
    if Path(name).name != name or not record["full_generation_readback_verified"]:
        raise ValueError("Unexpected reference entry")
    path = destination / name
    source = record["uri"] + "#" + str(int(record["generation"]))
    if not path.exists():
        subprocess.run(["gcloud", "storage", "cp", source, str(path)], check=True)
    if path.stat().st_size != record["bytes"] or checksum(path) != record["sha256"]:
        raise ValueError("Remove the invalid reference and restore its pinned generation: " + name)
    return dict(record, classic_study_readback=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for n in ("manifest", "directory", "report"):
        parser.add_argument(n, type=Path)
    args = parser.parse_args()
    args.directory.mkdir(exist_ok=True)
    records = json.loads(args.manifest.read_bytes())["objects"]
    if len(records) != 10 or len({r["local_name"] for r in records}) != 10:
        raise ValueError("Unexpected study reference census")
    with ThreadPoolExecutor(max_workers=2) as workers:
        verified = list(workers.map(lambda r: restore(r, args.directory), records))
    result = {"paper": "P078", "prior_manifest_sha256": checksum(args.manifest), "objects": verified}
    with args.report.open("x") as out:
        json.dump(result, out, indent=2)
        out.write("\n")
