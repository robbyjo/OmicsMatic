"""Compare original Souporcell 2.5 cross-run candidate output with the packaged Java CLI."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import subprocess
import sys

SOURCE = "c8d47d946584bf3259c5f95b017d99d358d8afa1db2ad3dfcbf5140f7cb5ea56"
HEADER = ["experiment1_cluster", "experiment2_cluster", "loss"]


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rows(text):
    table = csv.reader(io.StringIO(text), delimiter="\t")
    if next(table) != HEADER:
        raise ValueError("Candidate header differs")
    return [(int(x), int(y), float(loss)) for x, y, loss in table]


def comparison(original, jar, a, b, shared, out, java):
    if sha(original) != SOURCE:
        raise ValueError("Provide the unmodified v2.5 shared_samples.py at commit 12f2cfd5")
    out.mkdir(parents=True, exist_ok=False)
    upstream = subprocess.run([sys.executable, str(original), "-1", str(a), "-2", str(b), "-n", str(shared)],
                              capture_output=True, text=True)
    (out / "original-stdout.txt").write_text(upstream.stdout, encoding="utf-8")
    (out / "original-stderr.txt").write_text(upstream.stderr, encoding="utf-8")
    if upstream.returncode != 0:
        raise ValueError("Original matcher failed. Inspect original-stderr.txt in the private output directory.")
    packaged = subprocess.run([java, "-jar", str(jar), "souporcell", "match", "--experiment1", str(a),
                                "--experiment2", str(b), "--shared", str(shared), "--out", str(out / "packaged")],
                               capture_output=True, text=True)
    (out / "packaged-stdout.txt").write_text(packaged.stdout, encoding="utf-8")
    (out / "packaged-stderr.txt").write_text(packaged.stderr, encoding="utf-8")
    if packaged.returncode != 0:
        raise ValueError("Packaged matcher failed. Inspect packaged-stderr.txt in the private output directory.")
    match = re.search(r"(?m)^experiment1_cluster\texperiment2_cluster\tloss$", upstream.stdout)
    if not match:
        raise ValueError("Original matcher omitted its published candidate table")
    expected = rows(upstream.stdout[match.start():])
    actual = rows((out / "packaged/results/candidates.tsv").read_text(encoding="utf-8"))
    axes_equal = [(x, y) for x,y,_ in expected] == [(x, y) for x,y,_ in actual]
    if not axes_equal:
        raise ValueError("Cluster pairs or original tie order differ")
    losses = [(x[2], y[2]) for x, y in zip(expected, actual)]
    if any(not math.isclose(x,y,rel_tol=1e-13,abs_tol=1e-14) for x,y in losses):
        raise ValueError("Numeric differences exceed cross-runtime tolerance")
    report = dict(source_sha256=SOURCE, jar_sha256=sha(jar), status="passed", reported_rows=len(expected),
                  ordered_candidate_axes_equal=axes_equal, exact_loss_values=sum(x == y for x,y in losses),
                  maximum_absolute_loss_difference=max((abs(x-y) for x,y in losses), default=0),
                  relative_tolerance=1e-13, absolute_tolerance=1e-14)
    (out / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", type=Path, required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--experiment1", type=Path, required=True)
    parser.add_argument("--experiment2", type=Path, required=True)
    parser.add_argument("--shared", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    print(json.dumps(comparison(args.original, args.jar, args.experiment1, args.experiment2, args.shared, args.out, args.java)))
