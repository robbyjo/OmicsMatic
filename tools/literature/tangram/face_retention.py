"""Verify two private facial atlas fits and save a public aggregate recovery receipt."""
import argparse
import hashlib
import json
from pathlib import Path

SECTIONS = {
    "A1": ("P094-Periocular-public-reference-v1", "AGGREGATE-GENE-DIAGNOSTICS.json", "exit-status"),
    "B1": ("P094-Anterior-public-reference-v1", "AGGREGATE.json", "retry-exit-status"),
}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for part in iter(lambda: stream.read(8 * 1024**2), b""):
            h.update(part)
    return h.hexdigest()


def save(path, obj):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(obj, stream, indent=2)
        stream.write("\n")


def verify(root, out):
    if out.exists():
        raise FileExistsError(out)
    sections = {}
    for section, (directory, aggregate, completion) in SECTIONS.items():
        place = root / directory
        if (place / completion).read_text().strip() != "0":
            raise ValueError("Incomplete section " + section)
        summary = json.loads((place / aggregate).read_bytes())
        projection = json.loads((place / "NATIVE-PROJECTION.json").read_bytes())
        size = summary["spots"] * summary["reference_categories"]
        if not (summary["numerical_comparison_passed"] and summary["section"] == section
                and projection["native"]["numerically_exact_values"] == size):
            raise ValueError("Section comparison differs")
        required = {"direct/mapping.h5ad", "direct/cell-type-scores.tsv", "direct/training-genes.json",
                    "packaged/results/mapping.h5ad", "packaged/results/cell-type-scores.tsv",
                    "packaged/results/runtime.json", "packaged/manifest.yaml", "prepared/preparation.json",
                    "native-projection/results/cell-type-scores.tsv", "native-projection/manifest.yaml"}
        manifest = place / "RETAINED-SHA256.json"
        records = {}
        for path in sorted(place.rglob("*")):
            if path.is_symlink():
                raise ValueError("Unexpected symlink " + str(path))
            if path.is_file() and path != manifest:
                records[path.relative_to(place).as_posix()] = dict(bytes=path.stat().st_size, sha256=digest(path))
        if not required.issubset(records):
            raise ValueError("Missing scientific files in " + section)
        if manifest.exists():
            if json.loads(manifest.read_bytes()) != records:
                raise ValueError("Retained study files changed")
        else:
            save(manifest, records)
        # Read back from disk independently of the digest pass that constructed the manifest.
        for name, item in json.loads(manifest.read_bytes()).items():
            if digest(place / name) != item["sha256"]:
                raise ValueError("Retained study file failed readback")
        sections[section] = dict(private_directory="~/.local/share/omicsmatic/results/tangram/" + directory,
                                 files=len(records), bytes=sum(v["bytes"] for v in records.values()),
                                 private_manifest="RETAINED-SHA256.json", manifest_sha256=digest(manifest))
    save(out, dict(paper="P094", storage="Private on the authorized Linux host", sections=sections))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("receipt", type=Path)
    args = parser.parse_args()
    verify(args.root, args.receipt)
