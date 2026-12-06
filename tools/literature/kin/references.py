"""Mirror the authenticated public, simulated KIN pedigree reference and verify the pinned generation."""
import argparse
import hashlib
import json
import tarfile
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

COMMIT = "730066c8d5da174692c5fc66b7a276147e3a705f"
URL = "https://codeload.github.com/DivyaratanPopli/Kinship_Inference/tar.gz/" + COMMIT
DIGEST = "68a6561522efb6b36665d8fc61e5aff802ab1a6c90f2aa9c266cc6766141649e"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/kin/" + COMMIT + "/"


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("output", type=Path)
    args = cli.parse_args()
    data = args.archive.read_bytes()
    if len(data) != 13019545 or hashlib.sha256(data).hexdigest() != DIGEST:
        raise ValueError("Restored archive differs from the pinned original")
    members = []
    with tarfile.open(args.archive, "r:gz") as archive:
        prefix = "Kinship_Inference-" + COMMIT + "/KIN_toy_example/"
        for entry in archive:
            if entry.isfile() and entry.name.startswith(prefix):
                raw = archive.extractfile(entry).read()
                members.append(dict(path=entry.name[len(prefix):], bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest()))
    if len(members) != 26 or sum(r["bytes"] for r in members) != 1824129:
        raise ValueError("Published pedigree membership differs")
    row = mirror_original(args.archive, "Kinship_Inference-" + COMMIT + ".tar.gz", dict(source=URL, bytes=len(data), sha256=DIGEST), PREFIX)
    result = dict(status="PASS", commit=COMMIT, objects=[row], pedigree_members=members)
    with args.output.open("x", encoding="utf8") as output:
        json.dump(result, output, indent=2)
        output.write("\n")


if __name__ == "__main__":
    main()
