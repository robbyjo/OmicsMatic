# SPDX-License-Identifier: GPL-3.0-or-later
"""Fetch or independently verify three public human Tapestri controls."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import runpy
import shutil
import subprocess
import tempfile
import urllib.request

HERE = Path(__file__).resolve().parent
CONTROLS = {
    "amlmix.h5": ("https://zenodo.org/api/records/24992360/files/4-cell-lines-AML-multiomics.dna%2Bprotein.h5/content",
                  57694524, "1699f23e7c4fe9b1779950c9bea5d63cb3831aa3b8e9e1e5aaa077a783607ea2"),
    "pbmc.h5": ("https://raw.githubusercontent.com/MissionBio/mosaic-jupyter/4589bf6fe99af1a318193500a5d87f8fe8612aa9/exampleH5/2pbmcmix.h5",
                5398402, "623e06a92af2ff7a610630b89cc14a747eaac07ba4940b9daa1a7c07c167d83d"),
    "panelv1.h5": ("https://zenodo.org/api/records/11094529/files/tapestri-experiment01-panelv1.h5/content",
                   406261086, "a290d33f66d52b37e6af14063c70b640ddd90b8f469ae39a2e494c55777a5c22"),
}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def validate(path, size, digest):
    require(path.stat().st_size == size and sha(path) == digest, f"Wrong content for {path}")


def fetch(folder):
    folder.mkdir()
    for name, (url, size, digest) in CONTROLS.items():
        with tempfile.TemporaryDirectory(dir=folder) as temp:
            dest = Path(temp) / name
            with urllib.request.urlopen(url, timeout=500) as response, dest.open("xb") as stream:
                shutil.copyfileobj(response, stream)
            validate(dest, size, digest)
            dest.rename(folder / name)


def read(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def handoff(path, run, temp):
    """All markers artificially pass review. Check only serialization and complete-case accounting."""
    header, *data = read(path)
    markers = temp / (path.stem + "-markers.tsv")
    with markers.open("x", encoding="utf8", newline="") as stream:
        w = csv.writer(stream, delimiter="\t")
        w.writerow(["marker", "nonsynonymous", "intronic", "reviewed", "vaf"])
        for marker in header[1:]:
            w.writerow([marker, 1, 0, 1, 0.05])
    dest = run("handoff-" + path.stem, "cells", path, 0, "--markers", markers, "--filter", "both")
    counts = [sum(row[j] != "NA" for row in data) for j in range(1, len(header))]
    require([(r[0], int(r[1]), r[6]) for r in read(dest / "markers.tsv")[1:]] ==
            list(zip(header[1:], counts, ["keep"] * len(counts))), "Marker handoff mismatch")
    expected = Counter("".join(row[1:]).replace("2", "1") for row in data if "NA" not in row[1:])
    require([(r[0], int(r[1])) for r in read(dest / "profiles.tsv")[1:]] == sorted(expected.items()),
            "Complete-cell profiles differ")
    return dict(synthetic_annotations=True, rows=len(data), markers=len(counts),
                complete=sum(expected.values()), profiles=len(expected))

def verify(args, temp):
    import h5py
    paths = {k[:-3]: args.inputs / k for k in CONTROLS}
    for name, (_, size, digest) in CONTROLS.items():
        validate(args.inputs / name, size, digest)
    outcomes = {}

    def run(name, mode, src, code=0, *extra):
        folder = temp / name
        cmd = [args.java, "-XX:ActiveProcessorCount=2", "-Xmx3g", "-jar", args.jar.resolve(),
               "clone-tracking", mode, "--input", src, "--out", folder, *extra, "--no-config", "--no-log"]
        result = subprocess.run(cmd, capture_output=True, timeout=900)
        require(result.returncode == code, f"{name} exit {result.returncode} {result.stderr[-800:]!r}")
        status = json.loads((folder / "analysis-status.json").read_text(encoding="utf8"))
        warnings = (folder / "WARNINGS.md").read_text(encoding="utf8")
        require(status["exit_code"] == code and warnings.strip(), name)
        if code:
            require({p.name for p in folder.iterdir()} == {"analysis-status.json", "manifest.yaml", "WARNINGS.md"}
                    and ("SKIP3" if code == 3 else "FAIL2") in warnings, name)
        else:
            require(status["status"] == "completed-with-warnings", name)
        outcomes[name] = status
        return folder

    run("absent", "tapestri-variants", temp / "absent.h5", 3)
    run("called-only", "tapestri-cells", paths["pbmc"], 3)
    invalid = temp / "invalid.h5"
    invalid.write_bytes(b"invalid HDF5")
    run("bad-file", "tapestri-cells", invalid, 2)
    with h5py.File(invalid, "w") as h:
        h["assays/dna_read_counts/metadata/pipeline_version"] = "3.0.0"
    run("wrong-version", "tapestri-cells", invalid, 2)
    with h5py.File(invalid, "w") as h:
        h["assays/dna_read_counts/metadata/pipeline_version"] = "2.0.2"
        g = h.create_group("all_barcodes/dna_read_counts")
        g["ra/barcode"] = ["a", "b"]
        g["ra/sample_name"] = ["sample1", "sample2"]
        g["ca/id"] = ["X"]
        g["layers/read_counts"] = [[0], [0]]
    mixed = run("merged", "tapestri-cells", invalid, 2)
    require("unmerged" in (mixed / "WARNINGS.md").read_text(encoding="utf8"), "Missed multiple samples")
    with h5py.File(invalid, "r+") as h:
        del h["all_barcodes/dna_read_counts/ra/sample_name"]
    empty = run("no-candidates", "tapestri-cells", invalid)
    require("NO_RESULT" in (empty / "WARNINGS.md").read_text(encoding="utf8"), "No-result state")
    checks, downstream = {}, {}
    for mode, labels in [("variants", ["amlmix", "pbmc"]), ("cells", ["amlmix", "panelv1"])]:
        check = runpy.run_path(str(HERE / f"check_{mode}.py"))["check"]
        for label in labels:
            key = f"{mode}-{label}"
            folder = run(key, "tapestri-" + mode, paths[label])
            checks[key] = check(paths[label], folder)
            metrics = dict(read(folder / "summary.tsv")[1:])
            if mode == "cells":
                require(int(metrics["disagreements"]) == 0 and
                        int(metrics["cells"]) == (1313 if label == "amlmix" else 3555), key)
            else:
                require(int(metrics["cell_differences"]) == (0 if label == "amlmix" else 11)
                        and int(metrics["mask_differences"]) == int(metrics["variant_differences"]) == 0, key)
                if label == "pbmc":
                    require("11 cell flags" in (folder / "WARNINGS.md").read_text(encoding="utf8"), key)
                else:
                    for matrix in ["cells.tsv", "masked.tsv"]:
                        downstream[matrix] = handoff(folder / matrix, run, temp)
            print(key, "PASS", flush=True)
    return dict(status="PASS", jar_sha256=sha(args.jar), checks=checks, handoff=downstream, outcomes=outcomes,
                verifier_sha256={p.name: sha(p) for p in HERE.glob("*.py")},
                scope="Recomputation on public controls only. Review stored differences. No original R006 run.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sources = parser.add_mutually_exclusive_group(required=True)
    sources.add_argument("--fetch", type=Path, help="Download the controls into a NEW directory and exit")
    sources.add_argument("--inputs", type=Path, help="Verify existing controls offline")
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.fetch:
        fetch(args.fetch)
        return
    if not args.jar or not args.out or args.out.exists():
        parser.error("Verification needs --jar and a new --out report path")
    with tempfile.TemporaryDirectory() as root:
        data = verify(args, Path(root))
    payload = json.dumps(data, indent=2, allow_nan=False) + "\n"
    with args.out.open("x", encoding="utf8") as stream:
        stream.write(payload)


if __name__ == "__main__":
    main()
