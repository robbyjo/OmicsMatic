#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Recheck supplied BD labels, cell metrics and expression splits against public files."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import reference

PREFIX = "GSM7744280_PBMC_WTA-ST"
MOUSE = "GSE301172_balbc_raw.rds"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(args):
    result = subprocess.run(args)
    if result.returncode == 3:
        raise FileNotFoundError("Review the prerequisite identified by the command")
    require(result.returncode == 0, "Check program diagnostics and inputs for " + str(args[0]))


def prepare(inputs, folder, rscript):
    folder.mkdir()
    reference.prepare(inputs, folder)
    run([rscript, "--vanilla", HERE / "prepare.R", inputs / MOUSE, folder / "mouse"])


def check_matlab(inputs):
    """Compare all 50 million entries, including implicit and explicitly stored zeroes."""
    import h5py
    import numpy as np
    raw = gzip.decompress((inputs / (PREFIX + ".mat.gz")).read_bytes())
    with h5py.File(io.BytesIO(raw), "r") as archive:
        matrix = archive["session"]
        def labels(name):
            return ["".join(map(chr, archive[item][:].ravel())) for item in matrix[name][0, :]]
        ids = labels("CellID")
        genes = labels("genenamelistori")
        require((len(ids), len(genes)) == (2983, 16804), "Unexpected WTA dimensions")
        with gzip.open(inputs / (PREFIX + "_RSEC_MolsPerCell.csv.gz"), "rt", encoding="utf8") as f:
            reader = (line.rstrip("\r\n") for line in f if not line.startswith("#"))
            require(next(reader).split(",") == ["Cell_Index", *genes], "MAT gene order differs")
            expected = np.empty((len(ids), len(genes)), dtype=np.int32)
            for i, cell in enumerate(ids):
                key, values = next(reader).split(",", 1)
                require(key == cell, "MAT cell order differs")
                expected[i] = np.fromstring(values, sep=",", dtype=np.int32)
            require(next(reader, None) is None, "Unexpected additional cells")
        for name in ("data", "masterdata"):
            require(np.array_equal(matrix[name][:], expected.T), "MAT count mismatch in " + name)
        return dict(cells=len(ids), genes=len(genes), entries=int(expected.size),
                    molecules=int(expected.sum()), matrices=["data", "masterdata"])


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def mouse_profile(prepared, output, profile):
    counts = Counter()
    tags = Counter()
    kept = []
    for a, b in zip(read_rows(prepared / "observations.tsv"), read_rows(output / "cells.tsv"), strict=True):
        for k in ("cell", "tag", "sample", "molecules", "mitochondrial", "detected"):
            require(a[k] == b[k], "Different mouse " + k + " at cell " + a["cell"])
        mt = float(a["percent_mt"])
        require(abs(mt - float(b["percent_mt"])) < 1e-7, "Mouse mitochondrial percentage differs")
        mol, features = int(a["molecules"]), int(a["detected"])
        counts.update(cells=1, molecules=mol, nonzero=features, mitochondrial=int(a["mitochondrial"]))
        tags[a["tag"]] += 1
        if profile == "multiplets":
            decision = "multiplet" if a["tag"] == "Multiplet" else "keep"
        elif mt > 20:
            decision = "over_20_percent_mt"
        elif profile == "p051-molecules" and mol > 300:
            decision = "over_300_molecules"
        elif profile == "p051-features" and features > 300:
            decision = "over_300_features"
        else:
            decision = "keep"
        require(decision == b["decision"], "Different filter decision for " + a["cell"])
        counts[decision] += 1
        if decision == "keep":
            kept.append(a["cell"])
    summary = {r["metric"]: int(r["value"]) for r in read_rows(output / "summary.tsv")}
    require(all(counts[k] == summary[k] for k in ("cells", "molecules", "nonzero", "mitochondrial")),
            "Mouse counts differ from Seurat metadata")
    require(summary["output_rows"] == len(kept), "Retained count differs")
    target = output / "retained"
    if kept:
        require((target / "barcodes.tsv").read_text().splitlines() == kept, "Retained set or order changed")
        # R writeLines uses the host newline. Compare every field and preserve gene order.
        def features(folder):
            return (folder / "features.tsv").read_bytes().replace(b"\r\n", b"\n")
        require(features(target) == features(prepared / "mex"), "Gene list changed")
    else:
        require(not target.exists(), "Empty selection should not produce a matrix")
    return dict(counts=dict(counts), tags=dict(tags), retained=len(kept),
                cells_sha256=sha(output / "cells.tsv"), metrics_sha256=sha(output / "metrics.tsv"))


def mouse_matrices(prepared, sets):
    import numpy as np
    from inspect import signature
    from scipy.io import mmread
    from threadpoolctl import threadpool_limits
    # Select matrix semantics explicitly where SciPy offers both matrices and arrays.
    opts = {"spmatrix": True} if "spmatrix" in signature(mmread).parameters else {}
    with threadpool_limits(limits=2):
        source = mmread(prepared / "mex/matrix.mtx", **opts).tocsc()
        require(source.shape == (25644, 35236) and source.nnz == 44488473, "Wrong source matrix")
        for output in sets:
            chosen = np.array([r["decision"] == "keep" for r in read_rows(output / "cells.tsv")])
            table = mmread(output / "retained/matrix.mtx", **opts).tocsc()
            require(table.shape == (source.shape[0], int(chosen.sum())), "Wrong filtered matrix size")
            positions = np.flatnonzero(chosen)
            for start in range(0, len(positions), 512):
                expected = source[:, positions[start:start+512]]
                observed = table[:, start:start+512]
                require(expected.nnz == observed.nnz and (expected != observed).nnz == 0,
                        "Retained matrix differs from the study counts")
            del table


def verify(args, work):
    prepared = work / "prepared"
    prepare(args.inputs, prepared, args.rscript)
    def analyze(label, matrix, calls, options, species="human", status="completed"):
        target = work / label
        run([args.java, "-Xmx4g", "-jar", args.jar, "bd-rhapsody", "summarize",
             "--species", species, "--matrix", matrix, "--calls", calls, *options, "--out", target])
        record = json.loads((target / "analysis-status.json").read_text())
        require(record == {"status": status, "exit_code": 0}, "Unexpected analysis status for " + label)
        return target
    demo = analyze("demo", prepared / "mex", prepared / "calls.csv",
                   ["--split", "--tag-reads", prepared / "reads.csv"])
    legacy = analyze("legacy", args.inputs / (PREFIX + "_RSEC_MolsPerCell.csv.gz"),
                     args.inputs / (PREFIX + "_Sample_Tag_Calls.csv.gz"), ["--split"])
    result = reference.verify(args.inputs, prepared, demo, legacy)
    result["matlab"] = check_matlab(args.inputs)
    mouse = prepared / "mouse"
    result["mouse"] = {}
    retained = []
    for profile, expected in [("p051-molecules", 0), ("p051-features", 10), ("multiplets", 32848)]:
        options = ["--exclude-multiplets"] if profile == "multiplets" else ["--qc", profile]
        target = analyze(profile, mouse / "mex", mouse / "calls.csv", options, "mouse",
                         "completed" if expected else "NO_RESULT")
        checked = mouse_profile(mouse, target, profile)
        require(checked["retained"] == expected, "Unexpected retained count for " + profile)
        result["mouse"][profile] = checked
        if expected:
            retained.append(target)
    mouse_matrices(mouse, retained)
    result["status"] = "verified"
    result["scope"] = "Count and split checks. Experimental tag discrepancies retained. No raw-data replay."
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--jar", type=Path)
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--java", default="java")
    p.add_argument("--prepare-only", action="store_true")
    args = p.parse_args()
    try:
        require(not args.out.exists(), "Choose a new --out destination")
        args.inputs = args.inputs.resolve()
        pins = json.loads((HERE / "sources.json").read_text(encoding="utf8"))
        require(len(pins) == 5 and len({v["name"] for v in pins}) == 5, "Expected five reference pins")
        for ref in pins:
            path = args.inputs / ref["name"]
            require(path.stat().st_size == ref["bytes"] and sha(path) == ref["sha256"],
                    "Restore the original " + path.name)
        if args.prepare_only:
            prepare(args.inputs, args.out, args.rscript)
            print("Prepared the vendor example and verified P051 study metadata.")
            return 0
        if not args.jar or not args.jar.is_file():
            raise FileNotFoundError("Supply --jar or choose --prepare-only")
        with tempfile.TemporaryDirectory(prefix="bd-rhapsody-") as folder:
            result = verify(args, Path(folder).resolve())
        with args.out.open("x", encoding="utf8") as f:
            json.dump(result, f, sort_keys=True, indent=2, allow_nan=False)
            f.write("\n")
        print("Verified BD count metrics, sample splits and P051 filter decisions.")
        print("WARNING. Check tag discrepancies. The 300-molecule rule retained no study cells.", file=sys.stderr)
        return 0
    except (FileNotFoundError, PermissionError, ImportError) as exc:
        print(f"SKIP3. Restore the pinned inputs and install the documented runtimes. {exc}", file=sys.stderr)
        return 3
    except Exception as exc:
        print(f"FAIL2. Check input integrity, versions, diagnostics and destination. {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
