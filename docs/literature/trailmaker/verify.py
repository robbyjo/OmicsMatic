# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the Java export, ranks, wells and P158 sample and feature thresholds."""
import argparse
import csv
import gzip
from itertools import zip_longest
import json
from pathlib import Path
import subprocess
import tempfile

import fetch
import loading
import partition
import ranks

HERE = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_study(ref, output, oracle):
    samples = {}
    totals = {}
    for kind, flags in (("cells", ("eligible", "pass")), ("features", ("keep",))):
        with (oracle / (kind + ".tsv")).open(encoding="utf8", newline="") as a, \
                (output / ("study_" + kind + ".tsv")).open(encoding="utf8", newline="") as b:
            r = csv.DictReader(a, delimiter="\t")
            j = csv.DictReader(b, delimiter="\t")
            require(r.fieldnames == j.fieldnames, kind + " headers")
            n = 0
            for n, (expected, observed) in enumerate(zip_longest(r, j), 1):
                require(expected and observed, kind + " row count")
                for key in flags:
                    require(expected[key] in ("TRUE", "FALSE"), "Missing R flag")
                    expected[key] = expected[key].lower()
                    totals[key] = totals.get(key, 0) + int(expected[key] == "true")
                require(observed == expected, f"{kind} disagreement at row {n}")
            totals[kind] = n
    require(totals == dict(eligible=82648, cells=82954, features=32292, keep=22999,
                           **{"pass": 52341}), "P158 counts changed")
    with gzip.open(ref / "GSE299740_cell_metadata.csv.gz", "rt", encoding="utf8", newline="") as m, \
            (oracle / "cells.tsv").open(encoding="utf8", newline="") as f:
        for cell, row in zip_longest(csv.DictReader(m), csv.DictReader(f, delimiter="\t")):
            require(cell and row and cell["bc_wells"] == row["barcode"], "Unexpected cell order")
            group = samples.setdefault(cell["sample"], [0, 0, 0])
            group[0] += 1
            group[1] += row["eligible"] == "TRUE"
            group[2] += row["pass"] == "TRUE"
    with (output / "study_samples.tsv").open(encoding="utf8", newline="") as s:
        t = csv.reader(s, delimiter="\t")
        require(next(t) == ["sample", "input", "eligible", "pass"], "Study sample header")
        require(list(t) == [[k, *map(str, samples[k])] for k in sorted(samples)], "Sample totals")
    require(len(samples) == 11 and samples["test_1k_"] == [113, 113, 113], "Check sample identities")
    return dict(status="PASS", totals=totals, input_eligible_pass=samples,
                scope="Through the authors' pre-SCTransform subset. Figure 1m is not reproduced.")


def run(args, folder):
    ref = args.inputs
    fetch.verify(ref)
    report = dict(jar_sha256=fetch.digest(args.jar),
                  inputs={k: v[2] for k, v in fetch.FILES.items()},
                  verifier_sha256={p.name: fetch.digest(p) for p in sorted(HERE.iterdir())
                                   if p.suffix in {".py", ".R"}},
                  loading=loading.verify(ref))
    manifest = args.prepared or partition.prepare(ref, folder / "partition")
    oracle = args.oracle or folder / "oracle"
    if not args.oracle:
        subprocess.run([args.rscript, "--vanilla", HERE / "study.R", ref, oracle], check=True)
    combined = folder / "p158"
    metadata = folder / "metadata"
    unfiltered = ref / "GSE335423_cell_metadata.csv.gz"
    base = [args.java, "-Xmx6g", "-jar", args.jar, "splitpipe"]
    subprocess.run(base + ["trailmaker", "--libraries", manifest, "--stage", "filtered",
                           "--p158", "true", "--out", combined], check=True)
    report["matrix"] = partition.compare(ref, combined)
    report["filtered"] = ranks.verify(ref / "GSE299740_cell_metadata.csv.gz", combined)
    report["study"] = check_study(ref, combined, oracle)
    subprocess.run(base + ["ranks", "--cells", unfiltered, "--stage", "unfiltered",
                           "--out", metadata], check=True)
    report["unfiltered"] = ranks.verify(unfiltered, metadata)
    for path in (combined, metadata):
        require(json.loads((path / "analysis-status.json").read_text()) ==
                dict(status="completed-with-warnings", exit_code=0), "Missing status")
        require("Original Trailmaker execution skipped" in (path / "WARNINGS.md").read_text(),
                "Missing warning")
    report["tables"] = {p.relative_to(folder).as_posix(): fetch.digest(p)
                        for path in (combined, metadata) for p in sorted(path.glob("*.tsv"))}
    report["status"] = "PASS"
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "inputs", "out"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--prepared", type=Path, help="Reuse libraries.tsv from partition.prepare")
    parser.add_argument("--oracle", type=Path, help="Reuse both independent study.R outputs")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Supply a new report filename")
    with tempfile.TemporaryDirectory() as temp:
        report = run(args, Path(temp))
    with args.out.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")
    print("PASS. Combined matrix, both rank tables, sample and well summaries and P158 QC.")


if __name__ == "__main__":
    main()
