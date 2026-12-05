"""Verify the original RCTD vignette inputs and archive their fixed GCS generations."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "arriba"))
from mirror_references import mirror

PIN = "9f5dc33c8060f946c6072a138b70e189636e1435"
ORIGIN = "https://github.com/dmcable/spacexr"
PREFIX = "joehanes/omicsmatic/references/rctd/spacexr-2.2.1-" + PIN[:12] + "/"
INPUTS = ["Reference/Vignette/dge.csv", "Reference/Vignette/meta_data.csv",
          "SpatialRNA/Vignette/MappedDGEForR.csv", "SpatialRNA/Vignette/BeadLocationsForR.csv"]


def archive(repo):
    extdata = repo / "inst/extdata"
    results = []
    for name in INPUTS:
        member = "inst/extdata/" + name
        original = subprocess.check_output(["git", "cat-file", "blob", PIN + ":" + member], cwd=repo)
        digest = hashlib.sha256(original).hexdigest()
        if (extdata / name).read_bytes() != original:
            raise ValueError("Original vignette source differs: " + member)
        meta = {"source_url": ORIGIN + "/blob/" + PIN + "/" + member, "git_commit": PIN}
        row = mirror(extdata, (name, meta), destination=PREFIX)
        if not row["full_generation_readback_verified"] or row["sha256"] != digest or row["bytes"] != len(original):
            raise ValueError("Stored reference differs: " + member)
        results.append(row)
    return {"scope": "Complete original cerebellum Slide-seq and snRNA-seq example inputs used by both direct fits",
            "source": ORIGIN, "commit": PIN, "objects": results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repository", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result = archive(args.repository)
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
