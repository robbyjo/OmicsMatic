"""Reverify the three shared original sources and combine their generation records with this EWCE mirror."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--new", required=True, type=Path)
    parser.add_argument("--prior", required=True, type=Path)
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    files = json.loads(args.new.read_bytes())["files"]
    prior = json.loads(args.prior.read_bytes())["files"]
    local = {"ctd-EH5376.rda": "reference/ctd.rda", "ctd_AIBS.rds": "reference/ctd_AIBS.rds",
             "EWCE_1.16.0.tar.gz": "EWCE_1.16.0.tar.gz"}
    for name, relative in local.items():
        item = prior[name]
        with (args.root / relative).open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != item["sha256"]:
                raise ValueError(f"Restored source differs for {name}")
        with subprocess.Popen(["gcloud", "storage", "cat", item["uri"] + "#" + item["generation"]],
                              stdout=subprocess.PIPE) as reader:
            got = hashlib.file_digest(reader.stdout, "sha256").hexdigest()
            if reader.wait() or got != item["sha256"]:
                raise ValueError(f"Generation readback differs for {name}")
        files[name] = dict(item, reverified_for_ewce=True)
    if len(files) != 9 or not all(x["full_generation_readback_verified"] for x in files.values()):
        raise ValueError("The nine required generation readbacks are incomplete")
    receipt = {"status": "PASS", "files": files, "bytes": sum(r["bytes"] for r in files.values()),
               "sources_reused_in_place": sorted(local)}
    with args.out.open("x") as out:
        json.dump(receipt, out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
