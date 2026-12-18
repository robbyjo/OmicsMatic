# SPDX-License-Identifier: GPL-3.0-or-later
"""Independently compare the archived P017 family table or one NUP62 BUSTED control."""
import argparse
import csv
from decimal import Decimal
import hashlib
from itertools import zip_longest
import json
import os
from pathlib import Path
import subprocess
import tempfile


def require(valid, message):
    if not valid:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def java(args, out, *tokens):
    process = subprocess.run([args.java, "-jar", args.jar, "hyphy", *tokens, "--out", out,
                              "--no-log", "--no-config"])
    if process.returncode == 3:
        raise SystemExit(3)
    process.check_returncode()
    require(json.loads((out / "analysis-status.json").read_text())["status"] == "completed",
            "Incomplete output")
    require("WARNING" in (out / "WARNINGS.md").read_text(encoding="utf8"), "Missing warning")


def flags(dnds):
    return ("yes" if dnds < Decimal("0.5") else "no", "yes" if dnds <= Decimal("0.5") else "no")


def screen(args, sources, temp):
    expected, = (r for r in sources["references"] if r["name"] == "FESNov_fams_stats.tab")
    require(sha(args.stats) == expected["sha256"], "Expected original Zenodo table")
    out = temp / "screen"
    java(args, out, "screen", "--stats", args.stats)
    total = zero = below = 0
    peak = Decimal(0)
    with args.stats.open(encoding="utf8", newline="") as left, \
            (out / "families.tsv").open(encoding="utf8", newline="") as right:
        rows = csv.DictReader(left, delimiter="\t")
        actual = csv.reader(right, delimiter="\t")
        require(next(actual) == ["code", "dnds", "results_lt_0_5", "methods_le_0_5"], "Unexpected columns")
        for row, parsed in zip_longest(rows, actual):
            require(row and parsed, "Different row counts")
            dnds = Decimal(row["dnds"])
            require(parsed == [row["code"], row["dnds"], *flags(dnds)], f"Mismatch at row {total + 2}")
            total += 1
            zero += dnds.is_zero()
            below += dnds < Decimal("0.5")
            peak = max(peak, dnds)
    require((total, zero, below, str(peak)) == (404085, 1477, 404085, "0.4999584586655862"),
            "Study totals differ")
    return dict(rows=total, zero=zero, below=below, maximum=str(peak),
                families_sha256=sha(out / "families.tsv"))


def values(path):
    raw = json.loads(path.read_text(encoding="utf8"), parse_float=Decimal, parse_int=Decimal)
    model = raw["fits"]["MG94xREV with separate rates for branch sets"]
    rate, = model["Rate Distributions"]["non-synonymous/synonymous rate ratio for *test*"]
    require(rate[1] == 1, "Unexpected dN/dS shape")
    test = raw["test results"]
    return rate[0], test["LRT"], test["p-value"]


def compare(args, sources, temp):
    hashes = sources["derived_control_sha256"]
    require(sha(args.alignment) == hashes["codon.fa"] and sha(args.tree) == hashes[args.origin + ".nwk"],
            "Expected the specified NUP62 control alignment and tree")
    home = args.runtime.resolve()
    direct = args.direct_json
    if direct is None:
        direct = temp / "fit.json"
        command = [home / "bin/hyphy", f"LIBPATH={home}/share/hyphy", "CPU=1",
                   "ENV=SetParameter(RANDOM_SEED,1729,0);", "busted", "--alignment",
                   args.alignment.resolve(), "--tree", args.tree.resolve(), "--output", direct]
        with (temp / "reference.log").open("wb") as log:
            subprocess.run(command, cwd=temp, env=dict(os.environ, OMP_NUM_THREADS="1",
                           LD_LIBRARY_PATH=str(home / "lib")), stdin=subprocess.DEVNULL,
                           stdout=log, stderr=subprocess.STDOUT, check=True)
    reference = values(direct)
    out = temp / "adapter"
    java(args, out, "busted", "--alignment", args.alignment, "--tree", args.tree,
         "--tree-origin", args.origin, "--runtime", home, "--seed", "1729")
    fitted = values(out / "fit.json")
    require(fitted == reference, f"Seeded fit differs. Direct {reference}, adapter {fitted}")
    saved = temp / "summary"
    java(args, saved, "summarize", "--json", direct)
    for result in (out, saved):
        with (result / "estimate.tsv").open(encoding="utf8", newline="") as stream:
            row, = csv.DictReader(stream, delimiter="\t")
        require([row["sequences"], row["codons"]] == ["25", "589"], "Alignment size differs")
        require(tuple(Decimal(row[k]) for k in ("dnds", "lrt", "p_value")) == reference, "Estimate differs")
        require((row["results_lt_0_5"], row["methods_le_0_5"]) == flags(reference[0]), "Threshold differs")
    return dict(tree=args.origin, direct_sha256=sha(direct), adapter_sha256=sha(out / "fit.json"),
                dnds=str(fitted[0]), lrt=str(fitted[1]), p_value=str(fitted[2]),
                estimate_sha256=sha(out / "estimate.tsv"), direct_summary_matches=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--java", default="java")
    ap.add_argument("--jar", type=Path, required=True)
    ap.add_argument("--stats", type=Path, help="Original Zenodo table for the Java-only screen")
    ap.add_argument("--runtime", type=Path, help="Pinned install.py prefix for the NUP62 comparison")
    ap.add_argument("--alignment", type=Path)
    ap.add_argument("--tree", type=Path)
    ap.add_argument("--origin", choices=["protein", "codon"])
    ap.add_argument("--direct-json", type=Path, help="Reuse your matching direct seed 1729 fit")
    args = ap.parse_args()
    profile = [args.runtime, args.alignment, args.tree, args.origin]
    if (any(profile) or args.direct_json) and not all(profile):
        ap.error("Supply --runtime, --alignment, --tree and --origin together")
    if not args.stats and not args.runtime:
        ap.error("Select --stats or the NUP62 comparison")
    sources = json.loads(Path(__file__).with_name("sources.json").read_text(encoding="utf8"))
    report = dict(jar_sha256=sha(args.jar))
    with tempfile.TemporaryDirectory() as folder:
        if args.stats:
            report["screen"] = screen(args, sources, Path(folder))
        if args.runtime:
            report["control"] = compare(args, sources, Path(folder))
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as exc:
        raise SystemExit(f"Comparison failed. Check input checksums, dependencies and supplied paths. {exc}")
