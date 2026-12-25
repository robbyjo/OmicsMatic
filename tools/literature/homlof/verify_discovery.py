# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify study-stats homlof-discovery using openpyxl, R and complete small subsets.

Use Python 3.10+ with openpyxl, a local Rscript and the unmodified R044 workbook.
All files from this check go in a new output directory. Only summary.json is
intended for publication. No participant records are read from the study.
"""

import argparse
import csv
import hashlib
import itertools
import json
import math
import os
import re
import statistics
import subprocess
from collections import Counter
from pathlib import Path

import openpyxl

SHA = "8c9dbc6a4c31d754c30425b28b61bee89f21c6c42b766c98559640391ddfe26b"
CODES = ("PGR", "NFE", "SAS", "AFR", "FIN", "REM", "AMR", "EAS", "ASJ", "MID", "AMI")
THRESHOLDS = (1, 2, 10)
EXACT_TOL = 1e-8
MC_TOL = 0.08
TABLES = ("curve.tsv", "comparisons.tsv", "populations.tsv")


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_table(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def indexed(path, key, keys):
    result = {}
    with path.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            name = key(row)
            require(name not in result, f"duplicate {name} in {path.name}")
            result[name] = row
    require(result.keys() == set(keys), f"unexpected or missing rows in {path}")
    return result


def point(row):
    return int(row["sample_size"]), int(row["threshold"])


def code(row):
    return row["population"]


def error(value, reference, tolerance, context):
    diff = abs(float(value) - reference)
    require(math.isfinite(diff) and diff <= tolerance,
            f"{context} got {value}, expected {reference} within {tolerance}")
    return diff


def workbook(path):
    require(sha(path) == SHA, "Restore the unmodified R044 supplementary workbook.")
    book = openpyxl.load_workbook(path, read_only=True, data_only=True)
    try:
        rows = book["S7 - homLoF calls by gene"].values
        header = next(rows)
        require(header[0].strip() == "Ensembl (v107) Gene"
                and header[2] == "Number of homLoF-carrying Individuals", "S7 layout")
        genes = {}
        for gene, _, count, _ in rows:
            require(gene not in genes and re.fullmatch(r"ENSG\d{11}", gene)
                    and type(count) is int and count > 0, "S7 gene or carrier count")
            genes[gene] = count
        rows = book["S8 - homLoF genes by population"].values
        require(next(rows)[3] == "gnomAD v4.1", "S8 reference")
        header = next(rows)
        sizes = {name: int(field.split("\nn=")[1].replace(",", ""))
                 for name, field in zip(CODES, header[2:-1], strict=True)}
        sets = {name: set() for name in CODES}
        seen = set()
        for gene, _, *flags, total in rows:
            require(gene not in seen and re.fullmatch(r"ENSG\d{11}", gene)
                    and all(type(flag) is bool for flag in flags)
                    and sum(flags) == total > 0, "S8 membership")
            seen.add(gene)
            for name, flag in zip(CODES, flags, strict=True):
                if flag:
                    sets[name].add(gene)
    finally:
        book.close()
    require(sets["PGR"] == genes.keys() and max(genes.values()) <= sizes["PGR"],
            "S7/S8 PGR mismatch")
    observed = {k: len(v) for k, v in sets.items()}
    exclusive = {k: len(v.difference(*(sets[j] for j in sets if j != k)))
                 for k, v in sets.items()}
    non_sas = set(CODES) - {"PGR", "SAS"}
    histogram = Counter(genes.values())
    totals = {
        "pgr_participants": sizes["PGR"],
        "gnomad_participants": sum(sizes[k] for k in CODES[1:]),
        "gnomad_non_sas_participants": sum(sizes[k] for k in non_sas),
        "pgr_genes": len(genes),
        "pgr_single_carrier_genes": histogram[1],
        "pgr_only": exclusive["PGR"],
        "pgr_only_vs_non_sas": len(sets["PGR"].difference(*(sets[k] for k in non_sas))),
        "any_population_genes": len(seen),
    }
    # Published checks are independent of the calculation inputs.
    require(totals == dict(pgr_participants=173303, gnomad_participants=807162,
                           gnomad_non_sas_participants=761616, pgr_genes=6476,
                           pgr_single_carrier_genes=2397, pgr_only=2298,
                           pgr_only_vs_non_sas=3323, any_population_genes=7954),
            f"R044 published counts disagree with workbook: {totals}")
    return sizes, observed, exclusive, histogram, totals


def check_public(run, args, env):
    sizes, observed, exclusive, histogram, totals = workbook(args.input)
    folder = run("public", "r044", args.input)
    manifest = (folder / "manifest.yaml").read_text(encoding="utf-8")
    for field, value in totals.items():
        require(re.search(rf"^r044_{field}: {value}$", manifest, re.M), field)
    populations = indexed(folder / "populations.tsv", code, CODES)
    for name, row in populations.items():
        require([int(row[k]) for k in ("participants", "observed", "exclusive")]
                == [sizes[name], observed[name], exclusive[name]], f"S8 {name}")

    n = sizes["PGR"]
    grid = [*range(0, n, 100), n]
    points = list(itertools.product(grid, THRESHOLDS))
    curve = indexed(folder / "curve.tsv", point, points)
    comparisons = indexed(folder / "comparisons.tsv", code, CODES[1:])
    queries = sorted(set(points) | {(sizes[k], 1) for k in comparisons if sizes[k] <= n})
    write_table(args.out / "histogram.tsv", ["carriers", "genes"], sorted(histogram.items()))
    write_table(args.out / "queries.tsv", ["sample_size", "threshold"], queries)
    r = subprocess.run([args.rscript, "--vanilla", Path(__file__).resolve().with_name("reference.R"),
                        str(n), "histogram.tsv", "queries.tsv", "expected.tsv"],
                       cwd=args.out, env=env, check=True, stdout=subprocess.PIPE, text=True)
    ref = indexed(args.out / "expected.tsv", point, queries)

    def compare(row, key):
        require(row["mean"] == row["sd"] == "NA" and int(row["replicates"]) == 0,
                f"unavailable joint data at {key}")
        if key[0] > n:
            require(row["expected"] == "NA", "oversized comparison must not extrapolate")
            return None
        return error(row["expected"], float(ref[key]["expected"]), EXACT_TOL, key)

    curve_error = max(compare(row, key) for key, row in curve.items())
    matches = {}
    for name, row in comparisons.items():
        require([int(row[k]) for k in ("available", "participants", "observed")]
                == [n, sizes[name], observed[name]], f"comparison {name}")
        require(row["status"] == ("OK" if sizes[name] <= n else "TOO_LARGE"), name)
        matches[name] = compare(row, (sizes[name], 1))
    skipped = sorted(k for k in matches if matches[k] is None)
    require(skipped == ["NFE"], "R044 infeasible groups")
    require("NFE" in (folder / "WARNINGS.md").read_text(encoding="utf-8"),
            "missing warning for NFE")
    return {
        "workbook_sha256": SHA, "article_counts": totals, "populations": len(populations),
        "carrier_classes": len(histogram), "gene_person_pairs": sum(k*v for k, v in histogram.items()),
        "grid_sizes": len(grid), "curve_values": len(curve), "curve_max_abs_error": curve_error,
        "matched_values": len(matches) - len(skipped), "too_large": skipped,
        "matched_max_abs_error": max(v for v in matches.values() if v is not None),
        "reference": r.stdout.strip(), "absolute_tolerance": EXACT_TOL,
        "table_sha256": {name: sha(folder / name) for name in TABLES},
    }


def check_sampling(run, folder):
    # Ten carriers of X, one empty participant and overlapping memberships.
    # Exhaustive enumeration avoids a second implementation of the Java RNG.
    people = ("XAB", "XA", "X", "XB", "XBC", "XC", "XC", "XAB", "XC", "XA", "")
    groups = "AAAABBBCCCC"
    roster = folder / "roster.tsv"
    pairs = folder / "pairs.tsv"
    write_table(roster, ["sample", "group"], ((f"s{i}", g) for i, g in enumerate(groups)))
    write_table(pairs, ["sample", "gene"],
                ((f"s{i}", gene) for i, genes in enumerate(people) for gene in genes))
    draws, matched = 25000, 10000
    options = ["participants", roster, "--carriers", pairs, "--step", "1", "--seed", "17",
               "--compare-groups", "true", "--replicates", str(draws),
               "--match-replicates", str(matched)]
    first = run("synthetic", *options)
    second = run("replay", *options)
    require(all(sha(first / name) == sha(second / name) for name in TABLES[:2]),
            "seed replay changed a table")

    def count(selected, threshold):
        counts = Counter(itertools.chain.from_iterable(selected))
        return sum(m >= threshold for m in counts.values())

    errors = {"expected": [], "mean": [], "sd": []}

    def assess(row, pool, size, threshold, replicates):
        require(int(row["replicates"]) == replicates, "draw count")
        values = [count(subset, threshold) for subset in itertools.combinations(pool, size)]
        expected = statistics.mean(values)
        # Population SD across all distinct subsets is the target of simulated sample SD.
        sd = statistics.pstdev(values)
        for field, ref in (("expected", expected), ("mean", expected), ("sd", sd)):
            tolerance = EXACT_TOL if field == "expected" or sd == 0 else MC_TOL
            errors[field].append(error(row[field], ref, tolerance, (size, threshold, field)))

    sizes = range(len(people) + 1)
    curve = indexed(first / "curve.tsv", point, itertools.product(sizes, THRESHOLDS))
    for (size, threshold), row in curve.items():
        assess(row, people, size, threshold, draws)
    comparisons = indexed(first / "comparisons.tsv", code, set(groups))
    for name, row in comparisons.items():
        members = [p for p, group in zip(people, groups) if group == name]
        pool = [p for p, group in zip(people, groups) if group != name]
        require(row["status"] == "OK" and int(row["participants"]) == len(members)
                and int(row["available"]) == len(pool)
                and int(row["observed"]) == count(members, 1), f"held-out group {name}")
        assess(row, pool, len(members), 1, matched)
    return {
        "participants": len(people), "subsets": 2**len(people), "thresholds": THRESHOLDS,
        "curve_values": len(curve), "curve_draws": draws, "complement_groups": len(comparisons),
        "matched_draws": matched, "seed": 17, "replay_identical": True,
        "absolute_tolerance": {"expected": EXACT_TOL, "simulation": MC_TOL},
        "max_abs_error": {key: max(values) for key, values in errors.items()},
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.jar, args.input, args.out = (p.resolve() for p in (args.jar, args.input, args.out))
    args.out.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, TEMP=str(args.out), TMP=str(args.out), TMPDIR=str(args.out))

    def run(name, profile, source, *options, expected=0):
        destination = args.out / name
        result = subprocess.run(
            [args.java, "-jar", args.jar, "study-stats", "homlof-discovery", "--profile",
             profile, "--input", source, *options, "--out", destination, "--no-config", "--no-log"],
            cwd=args.out, env=env, capture_output=True, text=True, errors="replace")
        require(result.returncode == expected, f"{name} exit {result.returncode}: {result.stderr}")
        status = json.loads((destination / "analysis-status.json").read_text(encoding="utf-8"))
        require(status["exit_code"] == expected, f"{name} status")
        if expected:
            token = {2: "FAIL2", 3: "SKIP3"}[expected]
            warnings = (destination / "WARNINGS.md").read_text(encoding="utf-8")
            require(token in warnings and token in result.stderr, f"{name} warnings")
            require(expected != 2 or "SHA-256" in warnings, "wrong hash diagnosis")
            require(not any((destination / p).exists() for p in (*TABLES, "work")),
                    f"{name} partial results")
        return destination

    public = check_public(run, args, env)
    synthetic = check_sampling(run, args.out)
    run("missing", "r044", args.out / "absent.xlsx", expected=3)
    bad = args.out / "wrong.xlsx"
    bad.write_bytes(b"invalid workbook for the digest check\n")
    run("hash_mismatch", "r044", bad, expected=2)
    summary = {"public": public, "synthetic": synthetic,
               "diagnostics": {"missing": "SKIP3", "hash_mismatch": "FAIL2", "partial_tables": 0}}
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n",
                                           encoding="utf-8", newline="\n")
    print("Verified all public and synthetic tables, seeded replay and missing/invalid inputs.")


if __name__ == "__main__":
    main()
