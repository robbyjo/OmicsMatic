"""Verify upstream Git blobs and select the two README loci without changing their fields."""
import argparse
import hashlib
import json
from pathlib import Path
import urllib.request

COMMIT = "6f993a3ca3a3708e6237bd2835449282ee65b901"
BASE = f"https://raw.githubusercontent.com/josefin-werme/LAVA/{COMMIT}/"
INPUTS = ["vignettes/data/" + name for name in (
    "g1000_test.bed", "g1000_test.bim", "g1000_test.fam", "test.loci", "input.info.txt",
    "sample.overlap.txt", "depression.sumstats.txt", "neuro.sumstats.txt", "bmi.sumstats.txt")]
FILES = ["README.md", "DESCRIPTION", *INPUTS]


def prepare(source, output):
    tree_url = f"https://api.github.com/repos/josefin-werme/LAVA/git/trees/{COMMIT}?recursive=1"
    with urllib.request.urlopen(tree_url) as response:
        objects = {obj["path"]: obj for obj in json.load(response)["tree"] if obj["type"] == "blob"}
    records = []
    for name in FILES:
        path = source / name
        size = path.stat().st_size
        sha256 = hashlib.sha256()
        blob = hashlib.sha1(f"blob {size}\0".encode())
        with path.open("rb") as stream:
            while block := stream.read(1024 * 1024):
                blob.update(block)
                sha256.update(block)
        if (size, blob.hexdigest()) != (objects[name]["size"], objects[name]["sha"]):
            raise ValueError(f"upstream blob mismatch: {name}")
        records.append({"file": name, "url": BASE + name, "bytes": size,
                        "git_blob": blob.hexdigest(), "sha256": sha256.hexdigest()})
    loci = (source / "vignettes/data/test.loci").read_bytes().splitlines(keepends=True)
    assert loci[1].split()[0] == b"100" and loci[3].split()[0] == b"266" and len(loci) == 43
    out = output / "selected.loci"
    out.write_bytes(loci[0] + loci[1] + loci[3])
    result = {"study": "Original LAVA v0.1.0 distributed GWAS vignette", "tag": "v0.1.0",
              "commit": COMMIT, "git_tree_url": tree_url, "files": records,
              "original_loci": len(loci) - 1, "selected_loci": [100, 266],
              "selected_loci_sha256": hashlib.sha256(out.read_bytes()).hexdigest(),
              "phenotypes": ["depression", "neuro", "bmi"], "seed_before_process_input": 42,
              "source_access": "Upstream documents private installation with this vignette. Restore original files from their pinned URLs and check SHA256. No original reference payload is redistributed."}
    (output / "ORIGINAL-INPUTS.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    prepare(a.source, a.output)
