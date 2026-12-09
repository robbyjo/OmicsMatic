"""Restore published study reference bytes from exact GCS generations."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile


def valid(path, record):
    if not path.is_file() or path.stat().st_size != record["bytes"]:
        return False
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest() == record["sha256"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inventory", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    records = json.loads(args.inventory.read_text())["objects"]
    args.out.mkdir(parents=True, exist_ok=True)
    for item in records:
        if Path(item["name"]).name != item["name"] or not str(item["generation"]).isdecimal():
            raise ValueError("Invalid reference name or object generation")
        dest = args.out / item["name"]
        if dest.exists():
            if valid(dest, item):
                continue
            raise ValueError("Existing reference differs from its recorded digest")
        with tempfile.NamedTemporaryFile(dir=args.out, prefix=".restore-", delete=False) as handle:
            part = Path(handle.name)
        try:
            with part.open("wb") as out:
                subprocess.run(["gcloud", "storage", "cat", item["uri"] + "#" + item["generation"]],
                               stdout=out, check=True)
            if not valid(part, item):
                raise ValueError("Reference byte count or digest mismatch")
            part.replace(dest)
        finally:
            part.unlink(missing_ok=True)
    print("Verified", len(records), "generation-addressed study objects")


if __name__ == "__main__":
    main()
