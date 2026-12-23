#!/usr/bin/env python3
"""Compare native VST against original DESeq2, including the authors' public EPICC inputs."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
COMMIT = "ca98c2362073d66297a9d2d552ba8c6b06440fb0"
BASE = "https://raw.githubusercontent.com/JacobHouseham/EPICC_transcriptome/" + COMMIT + "/"
SOURCES = {
    "All_EPICC_counts.allgenes.txt.gz": "db39679bdb812e8f17aef2320f953cdc1ea82b6ddcf019806e32daa2bfe6dd1b",
    "compiledGeneInfo.txt.gz": "bc1eaeee5500fda9951c9e46d09b904bd3f7560579849922904b75c0e40667b4",
    "ribosomal_genes_hsa03010.txt": "ec303b95671d99197e7c9509a5452979a3ddc6b0f1a9c419158641876387b1db",
    "ListRNAPass.EPICC.txt": "ab98586517872db2fcdf455bf828b6fb4e21699bfd15436c7277a5cf0a256b9a",
    "2.gene_expression_normalisation_and_filtering.Rmd": "8785518d225d0ee659615cfedaccb8cde9a5b05450d1e10c48f63573a715e3e5",
}


def require(ok, why):
    if not ok:
        raise ValueError(why)


def sha(file):
    with file.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def compare(expected, actual, tol):
    total, maximum = 0, 0.
    with expected.open(encoding="utf-8") as a, actual.open(encoding="utf-8") as b:
        header = a.readline().rstrip("\n").split("\t")
        require(len(header) > 1 and header == b.readline().rstrip("\n").split("\t"), actual.name + " header")
        for i, (x, y) in enumerate(itertools.zip_longest(a, b), 2):
            require(x and y, actual.name + " row count")
            left, right = x.rstrip("\n").split("\t"), y.rstrip("\n").split("\t")
            require(len(header) == len(left) == len(right) and left[0] == right[0],
                    f"{actual.name} row {i} identity or width")
            for p, q in zip(left[1:], right[1:]):
                delta = abs(float(p) - float(q))
                if not math.isfinite(delta) or delta > tol:
                    raise ValueError(f"{actual.name} row {i}, error {delta}")
                maximum = max(delta, maximum)
                total += 1
    require(total > 0, "empty comparison")
    return {"values": total, "max_absolute_error": maximum}


def check_sources(source):
    for name, expected in SOURCES.items():
        require(sha(source / name) == expected, "Wrong EPICC input " + name)


def prepared(source, path):
    """Check R preparation separately against the source annotations and integer counts."""
    check_sources(source)
    ribosomal = set((source / "ribosomal_genes_hsa03010.txt").read_text().split())
    chrom = {"chr" + str(c) for c in [*range(1, 23), "X", "Y"]}
    keep = set()
    with gzip.open(source / "compiledGeneInfo.txt.gz", "rt") as f:
        fields = next(f).split()
        for text in f:
            row = dict(zip(fields, text.split(), strict=True))
            if row["Chr"] in chrom and row["Type"] == "protein_coding" and row["Name"] not in ribosomal:
                keep.add(row["GeneID"])
    selected = (source / "ListRNAPass.EPICC.txt").read_text().split()
    seen = set()
    with gzip.open(source / "All_EPICC_counts.allgenes.txt.gz", "rt") as f, (path / "counts.tsv").open() as g:
        original = next(f).split()
        idx = [original.index(s) for s in selected]
        require(next(g).split() == ["gene", *selected], "EPICC sample order")
        for text in f:
            values = text.split()
            gene = values[0]
            if gene in keep:
                require(gene not in seen and g.readline().split() == [gene, *(values[j] for j in idx)],
                        "EPICC count selection or order")
                seen.add(gene)
        require(not g.readline() and len(seen) == 19671 and len(selected) == 297, "EPICC dimensions")
    dims, = read(path / "dimensions.tsv")
    require((dims["genes"], dims["samples"], dims["groups"]) == ("19671", "297", "28"), "patient design")
    require((dims.get("reference") == "trend-only" and dims["replaced"] == "NA") or
            (dims.get("reference") == "expanded" and dims["replaced"].isdigit() and
             0 <= int(dims["replaced"]) <= 19671), "unverified reference or replacement status")
    return dims


def run(args, counts, directory, *options, code=0):
    p = subprocess.run([args.java, "-jar", args.jar, "deseq2-normalize", "vst", "--counts", counts,
                        "--out", directory, *options, "--no-config", "--no-log"], capture_output=True, timeout=3700)
    require(p.returncode == code, (directory.name, p.returncode, p.stderr[-600:]))
    status = json.loads((directory / "analysis-status.json").read_text())
    require(status["exit_code"] == code and (directory / "WARNINGS.md").is_file(), "diagnostics")
    if code:
        token = "SKIP3" if code == 3 else "FAIL2"
        require(token.encode() in p.stderr and token in (directory / "WARNINGS.md").read_text(encoding="utf-8")
                and not list(directory.glob("*.tsv")), "incomplete failure handling")
    else:
        require(not (directory / "private").exists(), "private worker scratch was published")


def controls(args):
    base = args.reference / "control"
    out = args.out
    cases = {}
    for name, fit, extra in [
        ("mean", "mean", []), ("parametric", "parametric", []), ("local", "local", []),
        ("fast", "parametric", ["--nsub", "400"]), ("grouped", "mean", ["--groups", base / "groups.tsv"]),
        ("positive", "local", ["--type", "poscounts"]),
    ]:
        dest = out / name
        libs = ["--libraries", args.libraries] if args.libraries else []
        run(args, base / "raw.tsv", dest, "--fit", fit, "--rscript", args.rscript, *libs, *extra)
        case = compare(base / (name + ".tsv"), dest / "vst.tsv", 1e-8)
        case["actual_fit"] = read(dest / "trend.tsv")[0]["fit"]
        require(case["actual_fit"] == fit and case["values"] == 16000, "wrong synthetic control or trend")
        factors = "poscounts.tsv" if name == "positive" else "ratio.tsv"
        case["factors"] = compare(base / factors, dest / "size-factors.tsv", 1e-12)
        if name == "fast":
            require(read(base / "subset.tsv") == read(dest / "fit-rows.tsv"), "fast subset identities")
        # Replay the generated trend without R. No estimation or fitting options are supplied.
        native = out / (name + "-native")
        run(args, base / "raw.tsv", native, "--trend", dest / "trend.tsv", "--factors", dest / "size-factors.tsv")
        require(sha(native / "vst.tsv") == sha(dest / "vst.tsv"), "frozen trend replay")
        cases[name] = case
    run(args, base / "raw.tsv", out / "skip", "--fit", "parametric", "--rscript", out / "missing", code=3)
    run(args, base / "raw.tsv", out / "reject", "--trend", base / "raw.tsv", code=2)
    return {"controls": cases, "subset_exact": 400, "missing_runtime": 3, "bad_trend": 2}


def epicc(args):
    study = args.reference / "epicc"
    result = {"dimensions": prepared(args.source, study)}
    for name, options in [("supplied", ["--factors", study / "factors.tsv"]), ("estimated", [])]:
        dest = args.out / name
        run(args, study / "counts.tsv", dest, "--trend", study / "trend.tsv", *options)
        result[name] = compare(study / "expected.tsv", dest / "vst.tsv", 1e-8)
        result[name]["factors"] = compare(study / "factors.tsv", dest / "size-factors.tsv", 1e-12)
        require(result[name]["values"] == 5842287, "incomplete EPICC matrix")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, help="Five original files in one directory")
    parser.add_argument("--reference", required=True, type=Path)
    parser.add_argument("--rscript", type=Path)
    parser.add_argument("--libraries", help="Optional R library search list separated by the OS path separator")
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--trend-only", action="store_true",
                        help="Generate a faster reference without the expanded model or outlier replacement")
    parser.add_argument("operation", choices=["generate", "controls", "epicc"])
    args = parser.parse_args()
    if args.trend_only and args.operation != "generate":
        parser.error("--trend-only is only used when generating a reference")
    if args.operation != "controls" and not args.source:
        parser.error("Supply --source for EPICC")
    if args.operation != "epicc" and not args.rscript:
        parser.error("Supply --rscript for generation and fit controls")
    if args.operation == "generate":
        check_sources(args.source)
        args.reference.mkdir()
        env = os.environ.copy()
        if args.libraries:
            env["R_LIBS"] = args.libraries
        cmd = [args.rscript.resolve(), "--vanilla"]
        control = args.reference / "control"
        control.mkdir()
        subprocess.run([*cmd, HERE / "control.R"], cwd=control, env=env, check=True)
        options = ["trend-only"] if args.trend_only else []
        subprocess.run([*cmd, HERE / "reference.R", args.source, args.reference / "epicc", *options],
                       env=env, check=True)
        return
    if not args.out or not args.jar:
        parser.error("Supply --jar and --out to compare against an existing reference")
    args.out.mkdir()
    report = controls(args) if args.operation == "controls" else epicc(args)
    (args.out / "comparison.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report))


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as e:
        print("SKIP3. Restore the required input or runtime.", e, file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, subprocess.SubprocessError) as e:
        print("FAIL2. Check inputs and rerun in a new directory.", e, file=sys.stderr)
        sys.exit(2)
