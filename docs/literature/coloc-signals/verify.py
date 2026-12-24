#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the packaged coloc-signals command with original R fits on synthetic data."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile
from collections import defaultdict


KEY = ("comparison", "signal1", "signal2")
H = ("h0", "h1", "h2", "h3", "h4")
TOLERANCE = 1e-10


def check(condition, message):
    if not condition:
        raise ValueError(message)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def table(path, required):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(rows, [])
        check(len(header) == len(set(header)) and set(required) <= set(header),
              f"{path}: duplicate or missing columns in {header}")
        result = []
        for line, fields in enumerate(rows, 2):
            check(len(fields) == len(header), f"{path}:{line}: invalid row width")
            row = dict(zip(header, fields))
            check(all(row[k] for k in required), f"{path}:{line}: missing required value")
            result.append(row)
        check(result, f"{path}: no results")
        return result


def indexed(path, key, fields):
    records = {}
    for row in table(path, (*key, *fields)):
        identity = tuple(row[k] for k in key)
        check(identity not in records, f"{path}: duplicate ID {identity}")
        records[identity] = row
    return records


def same_ids(reference, actual, label):
    missing = set(reference) - set(actual)
    extra = set(actual) - set(reference)
    check(not missing and not extra,
          f"{label}: missing IDs {sorted(missing)[:4]}, unexpected IDs {sorted(extra)[:4]}")


def distribution(values, label):
    p = [float(v) for v in values]
    check(all(0 <= v <= 1 for v in p), f"{label}: invalid probability")
    check(abs(math.fsum(p) - 1) <= TOLERANCE, f"{label}: probabilities do not sum to one")
    return p


def posteriors(path, fields=()):
    groups = defaultdict(dict)
    for identity, row in indexed(path, (*KEY, "SNP"), ("posterior", *fields)).items():
        groups[identity[:-1]][identity[-1]] = row
    return groups


def ranking(values, passed):
    # Python sorting is stable. The input dict follows the original R SNP order.
    order = sorted(values, key=values.get, reverse=True)
    cumulative = 0.0
    cutoff = None
    for rank, snp in enumerate(order, 1):
        cumulative += values[snp]
        if cutoff is None and cumulative >= 0.95:
            cutoff = values[snp]
        member = passed and (cutoff is None or values[snp] >= cutoff)
        yield snp, rank, cumulative, member
    check(cutoff is not None, "Conditional posterior never reached 95% coverage")


def compare(tag, original, analysis, groups):
    expected = indexed(original / f"{tag}-expected.tsv", KEY, ("nsnps", *H))
    observed = indexed(analysis / "signals.tsv", KEY, ("nsnps", *H, "decision"))
    same_ids(groups, {k[0] for k in expected}, f"{tag} comparisons")
    same_ids(expected, observed, f"{tag} signal pairs")
    ref_snps = posteriors(original / f"{tag}-snps.tsv")
    java_snps = posteriors(analysis / "snps.tsv", ("rank", "cumulative", "in_set"))
    same_ids(expected, ref_snps, f"{tag} R SNP groups")
    same_ids(expected, java_snps, f"{tag} Java SNP groups")
    max_error = max_cumulative_error = 0.0
    count = passes = members = 0
    best = {}
    for key, ref in expected.items():
        label = f"{tag} {key}"
        actual = observed[key]
        h = distribution((ref[k] for k in H), label + " R hypotheses")
        fitted = distribution((actual[k] for k in H), label + " Java hypotheses")
        max_error = max(max_error, max(abs(a - b) for a, b in zip(h, fitted)))
        passed = h[4] > 0.8
        check((fitted[4] > 0.8) == passed and actual["decision"] == ("PASS" if passed else "FAIL"),
              f"{label}: wrong H4 decision")
        passes += passed
        group = groups[key[0]]
        best[group] = max(best.get(group, 0.0), h[4])

        left, right = ref_snps[key], java_snps[key]
        same_ids(left, right, label + " SNPs")
        check(int(ref["nsnps"]) == int(actual["nsnps"]) == len(left), f"{label}: wrong SNP count")
        count += len(left)
        # Use the R key order even if the Java command exports SNP rows in rank order.
        r_values = distribution((left[s]["posterior"] for s in left), label + " R SNPs")
        j_values = distribution((right[s]["posterior"] for s in left), label + " Java SNPs")
        max_error = max(max_error, max(abs(a - b) for a, b in zip(r_values, j_values)))
        java_ranks = {s: (rank, mass, member)
                      for s, rank, mass, member in ranking(dict(zip(left, j_values)), passed)}
        for snp, rank, mass, member in ranking(dict(zip(left, r_values)), passed):
            row = right[snp]
            java_rank, java_mass, java_member = java_ranks[snp]
            cumulative = float(row["cumulative"])
            check(math.isfinite(cumulative), f"{label} {snp}: nonfinite cumulative probability")
            max_cumulative_error = max(max_cumulative_error, abs(cumulative - mass),
                                       abs(cumulative - java_mass))
            check(int(row["rank"]) == rank == java_rank, f"{label} {snp}: wrong rank")
            check(member == java_member and row["in_set"] == str(member).lower(),
                  f"{label} {snp}: wrong conditional credible-set membership")
            members += member

    check(max_error <= TOLERANCE, f"{tag}: maximum posterior error {max_error}")
    check(max_cumulative_error <= TOLERANCE, f"{tag}: maximum cumulative error {max_cumulative_error}")
    # Group maxima use all comparisons, including those below the H4 cutoff.
    winners = {k for k, row in expected.items() if float(row["h4"]) == best[groups[k[0]]]}
    maxima = indexed(analysis / "maxima.tsv", KEY, ("nsnps", *H, "decision"))
    same_ids(winners, maxima, f"{tag} group maxima")
    check(list(maxima) == [k for k in observed if k in winners], f"{tag}: maxima out of order")
    selected = []
    for key, row in maxima.items():
        check(row == observed[key], f"{tag} {key}: maximum differs from signals.tsv")
        selected.append(dict(group=groups[key[0]], comparison=key[0], signal1=int(key[1]),
                             signal2=int(key[2]), h4=float(row["h4"])))
    return dict(signals=len(expected), snps=count, hypothesis_checks=5 * len(expected),
                passes=passes, credible_set_snps=members, maximum_absolute_error=max_error,
                maximum_cumulative_error=max_cumulative_error, maxima=selected)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "rscript", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    check(not args.out.exists() and args.out.parent.is_dir(), "Choose a new report in an existing directory")
    java, jar, rscript = [p.resolve(strict=True) for p in (args.java, args.jar, args.rscript)]
    reference = Path(__file__).resolve().with_name("reference.R")
    report = dict(jar_sha256=sha256(jar), reference_sha256=sha256(reference), reports={})
    with tempfile.TemporaryDirectory(prefix="coloc-signals-") as work:
        root = Path(work).resolve()
        original = root / "original"
        # Both processes inherit the same R_LIBS_USER. All transient analyses stay here.
        subprocess.run([rscript, "--vanilla", reference, original], cwd=root, check=True)
        plan = original / "pairs.tsv"
        pairs = indexed(plan, ("comparison",), ("group", "trait1", "trait2"))
        groups = {key[0]: row["group"] for key, row in pairs.items()}
        for tag in ("susie", "abf", "pvalue"):
            analysis = root / tag
            subprocess.run([java, "-jar", jar, "coloc-signals", "--traits", original / f"{tag}.tsv",
                            "--pairs", plan, "--method", "susie" if tag == "susie" else "abf",
                            "--rscript", rscript, "--p12", "1e-5", "--out", analysis],
                           cwd=root, check=True)
            runtime, = table(analysis / "runtime.tsv", ("R", "coloc", "susieR"))
            check(runtime["coloc"] in ("5.2.3", "6.0.3") and runtime["susieR"] == "0.14.2",
                  f"Unexpected {tag} runtime {runtime}")
            check(report.setdefault("runtime", runtime) == runtime, f"{tag}: different R runtime")
            report["reports"][tag] = compare(tag, original, analysis, groups)
            if tag != "susie":
                native = root / ("native-" + tag)
                subprocess.run([java, "-jar", jar, "coloc-signals", "--traits", original / f"{tag}.tsv",
                                "--pairs", plan, "--method", "abf", "--engine", "native",
                                "--p12", "1e-5", "--out", native], cwd=root, check=True)
                engine, = table(native / "runtime.tsv", ("engine", "method"))
                check(engine["engine"] == "native" and engine["method"] == "abf"
                      and not (native / "R.log").exists(), "Expected a Java ABF fit")
                report["reports"]["native_" + tag] = compare(tag, original, native, groups)
        check(sha256(jar) == report["jar_sha256"] and sha256(reference) == report["reference_sha256"],
              "An input changed during comparison")
    with args.out.open("x", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
