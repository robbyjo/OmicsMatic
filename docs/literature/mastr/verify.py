"""Compare the packaged mastr CLI against the pinned mastR matrix method."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import collections
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tarfile

PIN = "8564fda9d303116b134153c6cb2037ef59300fb823d35a9ccbf2e86117c3ec9b"


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


def sparse(case):
    counts = table(case / "counts.tsv")
    entries = [(i, j, v) for i, row in enumerate(counts[1:], 1)
               for j, v in enumerate(row[1:], 1) if v != "0"]
    genes = case / "genes.tsv"
    genes.write_text("".join(row[0] + "\n" for row in counts), encoding="utf-8")
    matrix = case / "counts.mtx"
    with matrix.open("x", encoding="utf-8") as out:
        print("%%MatrixMarket matrix coordinate integer general", file=out)
        print(len(counts)-1, len(counts[0])-1, len(entries), file=out)
        for entry in entries:
            print(*entry, file=out)
    return ["--matrix", matrix, "--genes", genes]


def compare(case, result, mean):
    meta = table(case / "cells.tsv")
    groups = {cell: labels for cell, *labels in meta[1:]}
    members = {cell: [name, pos, "retained"] for cell, name, pos in table(case / "members.tsv")[1:]}
    actual = table(result / "membership.tsv")
    check(actual[0] == ["cell", "pseudobulk", "position", "status"], "Unexpected membership columns")
    expected = [[cell, *members.get(cell, ["", "", "below_minimum"])] for cell in groups]
    check(actual[1:] == expected, f"Cell membership or draw order differs in {result}")
    sizes = collections.Counter(m[0] for m in members.values())
    samples = {m[0]: groups[cell] for cell, m in members.items()}
    ref = table(case / "reference.tsv")
    names = ref[0][1:]
    stats = table(result / "samples.tsv")
    check(stats == [["pseudobulk", "n_cells", *meta[0][1:]]] +
          [[name, str(sizes[name]), *samples[name]] for name in names], "Sample metadata differs")
    out = table(result / "pseudobulk.tsv")
    check(len(out) == len(ref) and out[0] == ref[0], "Pseudobulk axes differ")
    worst, missing, tested = 0.0, 0, 0
    for x, y in zip(out[1:], ref[1:]):
        check(x[0] == y[0] and len(x) == len(y), "Expression axes differ")
        for a, b in zip(x[1:], y[1:]):
            tested += 1
            if b == "NaN":
                check(a == b, "All-missing mean must be NaN")
                missing += 1
            else:
                delta = abs(float(a)-float(b))
                check(delta <= (1e-10 if mean else 0), f"{result} {x[0]} differs, {a} vs {b}")
                worst = max(worst, delta)
    return dict(cells=len(groups), retained=len(members), pseudobulks=len(names), values=tested,
                nan=missing, max_abs_error=worst, membership_sha256=digest(result / "membership.tsv"),
                output_sha256=digest(result / "pseudobulk.tsv"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for option in ("java", "jar", "rscript", "source", "work", "receipt"):
        p.add_argument("--" + option, required=True, type=Path)
    a = p.parse_args()
    tar = a.source / "mastR_1.8.0.tar.gz" if a.source.is_dir() else a.source
    check(digest(tar) == PIN, "Provide the unmodified Bioconductor 3.21 mastR 1.8.0 archive")
    check(not a.receipt.exists(), "Use a new --receipt path")
    a.work.mkdir(parents=True, exist_ok=False)
    method = a.work / "pseudo_samples-methods.R"
    with tarfile.open(tar, "r:gz") as source:
        method.write_bytes(source.extractfile("mastR/R/" + method.name).read())
    ref = Path(__file__).resolve().with_name("reference.R")
    rscript = a.rscript.resolve() if a.rscript.is_file() else a.rscript
    subprocess.run([rscript, "--vanilla", ref], check=True, cwd=a.work,
                   env=dict(os.environ, LC_ALL="C", LANGUAGE="en"), timeout=180)
    results = {}
    jar_hash = digest(a.jar)

    def invoke(case, name, args, code=0):
        out = case / name
        cmd = [a.java, "-jar", a.jar, "mastr", "pseudobulk", "--cells", case / "cells.tsv",
               *args, "--out", out, "--no-config", "--no-log"]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        check(proc.returncode == code, f"{name} returned {proc.returncode}\n{proc.stdout}\n{proc.stderr}")
        status = json.loads((out / "analysis-status.json").read_text())
        check(status["exit_code"] == code, "Inconsistent status")
        if code:
            tag = "FAIL2" if code == 2 else "SKIP3"
            check(tag in proc.stderr and tag in (out / "WARNINGS.md").read_text(encoding="utf-8"),
                  f"Missing prominent {tag}")
            check(not list(out.glob("*.tsv")), "Unexpected partial output")
        return out

    settings = {
        "paper_cutoff": [],
        "seeded": ["--max-cells", "100", "--seed", "42"],
        "fixed": ["--max-cells", "51", "--seed", "813", "--fun", "mean", "--scale", "100"],
        "na_mean": ["--fun", "mean", "--scale", "2.5"],
        "na_sum": [],
    }
    for label, opts in settings.items():
        case = a.work / label
        formats = {"wide": ["--counts", case / "counts.tsv"]}
        if not label.startswith("na_"):
            formats["sparse"] = sparse(case)
        for fmt, args in formats.items():
            out = invoke(case, fmt, [*args, *opts])
            results[label + "/" + fmt] = compare(case, out, "mean" in opts)
    case = a.work / "paper_cutoff"
    invoke(case, "missing", ["--counts", case / "absent.tsv"], 3)
    invoke(case, "invalid", ["--counts", case / "cells.tsv"], 2)
    check(digest(a.jar) == jar_hash and digest(tar) == PIN, "Comparison inputs changed")
    receipt = dict(tool="mastR 1.8.0", jar_sha256=jar_hash, source_sha256=PIN, method_sha256=digest(method),
                   reference_sha256=digest(ref), verifier_sha256=digest(Path(__file__)),
                   runtime=(a.work / "runtime.txt").read_text().splitlines(),
                   cases=results, exit_codes={"missing": 3, "invalid": 2})
    with a.receipt.open("x", encoding="utf-8") as out:
        json.dump(receipt, out, sort_keys=True, indent=2, allow_nan=False)
        out.write("\n")
    print(f"Verified {len(results)} mastR comparisons, SKIP3 and FAIL2")


if __name__ == "__main__":
    main()
