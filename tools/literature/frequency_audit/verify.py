#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit the human R006 frequency tables against workbook cells, integer sums and R."""
import argparse
import csv
import hashlib
import io
import json
import math
import runpy
import subprocess
import xml.etree.ElementTree as ET
import zipfile
from collections import defaultdict
from decimal import Decimal, ROUND_HALF_UP
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
HELPER = HERE.parent / "aml_recurrence" / "verify.py"
REFERENCE = HERE.parent / "aml_comparison" / "reference.R"
TRANSCRIPTION = HERE.parents[2] / "docs" / "literature" / "aml-comparison" / "RESULTS.json"
prior = runpy.run_path(str(HELPER))
check, write = prior["check"], prior["write"]
SCENARIOS = (323, 531, 762)
TOL = 2e-11


def sha(path):
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
        return digest.hexdigest()


def sources(book):
    pins = json.loads(TRANSCRIPTION.read_text(encoding="utf-8"))
    check(hashlib.sha256(book).hexdigest() == pins["workbook_sha256"] == prior["SOURCES"]["R006.xlsx"][1],
          "restore the original R006 workbook")
    with zipfile.ZipFile(io.BytesIO(book)) as z:
        formats = ET.fromstring(z.read("xl/styles.xml")).find("{*}cellXfs")
        table = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        cells = {cell.get("r"): cell for cell in table.findall(".//{*}c")}
        for row in range(3, 165):
            for column in ("B", "C"):
                style = int(cells[column + str(row)].get("s", "0"))
                check(formats[style].get("numFmtId") == "10", "expected Excel 0.00% format")
    observed = {}
    for item in prior["sheet"](book, 1)[2:-1]:
        discovery = Decimal(item["B"]) * 100
        count = int(discovery.quantize(Decimal(1), rounding=ROUND_HALF_UP))
        check(discovery.quantize(Decimal(".01"), rounding=ROUND_HALF_UP) == count, "discovery count")
        observed[item["A"]] = count, (Decimal(item["C"]) * 100).quantize(Decimal(".01"), rounding=ROUND_HALF_UP)
    labels = {gene: row["figure_label"] for gene, row in pins["results"]["r006"]["figure_annotations"].items()}
    check(len(observed) == 162 and len(labels) == 8 and set(labels) <= observed.keys(), "gene sets")
    check(observed["FLT3"] == (32, Decimal("25.00")), "FLT3 cell values")
    return observed, labels, pins


def denominators(observed):
    """Enumerate counts directly, without using the Java interval formula."""
    scores, detail, candidates = {}, {}, {}
    for n in range(1, 763):
        by_percent = defaultdict(list)
        for k in range(n + 1):
            printed = (Decimal(k * 100) / n).quantize(Decimal(".01"), rounding=ROUND_HALF_UP)
            by_percent[printed].append(k)
        unique = ambiguous = 0
        for gene, (_, percent) in observed.items():
            ks = by_percent.get(percent, [])
            unique += len(ks) == 1
            ambiguous += len(ks) > 1
            if n in SCENARIOS:
                state = "INCOMPATIBLE" if not ks else "UNIQUE" if len(ks) == 1 else "AMBIGUOUS"
                detail[gene, n] = (percent, 2, ks[0] if ks else "NA", ks[-1] if ks else "NA", len(ks), state)
                candidates[gene, n] = ks
        scores[n,] = (len(observed), unique + ambiguous, unique, ambiguous, len(observed) - unique - ambiguous)
    best = max(row[1] for row in scores.values())
    leaders = [n for (n,), row in scores.items() if row[1] == best]
    check(best == 161 and leaders == [323, 646], "denominator maximum")
    check([scores[n,][1] for n in SCENARIOS] == [161, 97, 95], "scenario totals")
    check([gene for gene in observed if not candidates[gene, 323]] == ["FLT3"], "unresolved frequencies")
    return scores, detail, candidates, dict(best_compatible=best, tied_denominators=leaders,
                                           compatible={str(n): scores[n,][1] for n in SCENARIOS})


@lru_cache(maxsize=8192)
def choose(n, k):
    return math.comb(n, k)


def integer_tail(a, n, k):
    """Compute both tails by probability ordering, with R's relative tie tolerance."""
    positives = a + k
    observed = choose(100, a) * choose(n, k)
    weights = [choose(100, i) * choose(n, positives - i)
               for i in range(max(0, positives - n), min(100, positives) + 1)]
    total = choose(100 + n, positives)
    check(sum(weights) == total, "incomplete conditional support")
    tail = sum(w for w in weights if w * 10_000_000 <= observed * 10_000_001)
    return Decimal(tail) / total


def agrees(p, label):
    if label.startswith("<"):
        return p < Decimal(label[1:])
    target = Decimal(label)
    return p.quantize(target, rounding=ROUND_HALF_UP) == target


def comparisons(observed, labels, candidates):
    tables, matches, annotations, sensitivity = {}, {}, {}, {}
    for gene, label in labels.items():
        a = observed[gene][0]
        for n in SCENARIOS:
            total = joint = 0
            for k in range(n + 1):
                if (a, n, k) not in tables:
                    tables[a, n, k] = integer_tail(a, n, k)
                p = tables[a, n, k]
                if agrees(p, label):
                    compatible = k in candidates[gene, n]
                    matches[gene, n, k] = float(p), int(compatible)
                    total += 1
                    joint += compatible
            annotations[gene, n] = 100, a, label, total, joint, "INFL3" if gene == "IFNL3" else gene
    joint_keys = [key for key, row in annotations.items() if row[4] > 0]
    check(joint_keys == [("PHIP", 323)], "joint label matches")
    a, pct = observed["FLT3"]
    for k in range(324):
        if (Decimal(k * 100) / 323).quantize(Decimal(1), rounding=ROUND_HALF_UP) == pct:
            tables[a, 323, k] = p = integer_tail(a, 323, k)
            sensitivity["FLT3", k] = 100, a, 323, 25, 0, a - 100 * k / 323, float(p)
    check(list(sensitivity) == [("FLT3", k) for k in (80, 81, 82)], "whole-percent hypothesis")
    return tables, matches, annotations, sensitivity


def compare(path, columns, indices, expected):
    """Require a complete one-to-one match and test even very small P values relatively."""
    remaining = {tuple(map(str, k)): v for k, v in expected.items()}
    maximum = 0.0
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        header = columns.split()
        check(next(rows) == header, path.name + " header")
        for row in rows:
            check(len(row) == len(header), path.name + " row width")
            key = tuple(row[i] for i in indices)
            check(key in remaining, f"unexpected or repeated row {key} in {path.name}")
            rest = [(c, x) for i, (c, x) in enumerate(zip(header, row)) if i not in indices]
            target = remaining.pop(key)
            check(len(rest) == len(target), "reference row width")
            for (col, value), ref in zip(rest, target):
                if col == "fisher_two_sided_p":
                    error = abs(float(value) / ref - 1)
                    check(error <= TOL, f"P mismatch in {path.name} for {key}")
                    maximum = max(maximum, error)
                elif col == "discovery_minus_comparison_pp":
                    check(abs(float(value) - ref) < 1e-12, f"effect mismatch for {key}")
                else:
                    check(value == str(ref), f"{path.name} {key} {col} expected {ref}, received {value}")
    check(not remaining, f"missing rows in {path.name}")
    return maximum


def reference(tables, out, rscript):
    counts = out / "tables.tsv"
    write(counts, [list("abcd"), *((a, 100-a, k, n-k) for a, n, k in tables)])
    output = subprocess.check_output([rscript, "--vanilla", REFERENCE, counts], text=True)
    results = output.splitlines()
    check(len(results) == len(tables), "R output length")
    maximum = 0.0
    for (key, expected), value in zip(tables.items(), results):
        error = abs(float(value) / float(expected) - 1)
        check(error <= TOL, f"R and integer sum disagree for {key}")
        maximum = max(maximum, error)
    return maximum


def run(args):
    book = args.workbook.read_bytes()
    observed, labels, pins = sources(book)
    jar = args.jar.resolve()
    jar_hash = sha(jar)
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    dest = out / "study"
    command = [args.java, "-jar", jar, "clone-tracking", "recurrence-audit", "--source", "r006",
               "--input", args.workbook.resolve(), "--out", dest, "--no-log", "--no-config"]
    result = subprocess.run(command, cwd=out, capture_output=True)
    check(result.returncode == 0, result.stderr.decode(errors="replace")[-1400:])
    check(json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
          == {"status": "completed-with-warnings", "exit_code": 0}, "study status")
    warnings = (dest / "WARNINGS.md").read_text(encoding="utf-8")
    for term in ("IFNL3", "INFL3", "FLT3", "Churchill", "323", "762"):
        check(term in warnings and term.encode("ascii") in result.stderr, "missing warning for " + term)
    primary, _ = prior["check_book"](book, dest)
    scores, detail, candidates, summary = denominators(observed)
    tables, matches, annotations, sensitivity = comparisons(observed, labels, candidates)
    compare(dest / "denominators.tsv", "comparison_n genes compatible unique ambiguous incompatible", (0,), scores)
    compare(dest / "counts.tsv", "gene comparison_n percent decimals count_min count_max candidates status",
            (0, 1), detail)
    compare(dest / "labels.tsv", "gene discovery_n discovery_carriers comparison_n reported_p "
            "p_matches joint_matches figure_gene", (0, 3), annotations)
    match_error = compare(dest / "matches.tsv", "gene comparison_n comparison_carriers fisher_two_sided_p "
                          "percent_matches", (0, 1, 2), matches)
    relaxed_error = compare(dest / "sensitivity.tsv",
                            "gene discovery_n discovery_carriers comparison_n percent decimals "
                            "comparison_carriers discovery_minus_comparison_pp fisher_two_sided_p", (0, 6), sensitivity)
    r_error = reference(tables, out, args.rscript)
    check(sha(jar) == jar_hash and sha(args.workbook) == pins["workbook_sha256"], "input changed")
    report = dict(
        jar_sha256=jar_hash, verifier_sha256=sha(Path(__file__)),
        helper_sha256=sha(HELPER), reference_sha256=sha(REFERENCE), transcription_sha256=sha(TRANSCRIPTION),
        workbook_sha256=pins["workbook_sha256"], figure_sha256=pins["figure_sha256"],
        figure_note="Uses the previous manual P transcription. INFL3 paired with IFNL3 as an assumption.",
        tables={p.name: sha(p) for p in sorted(dest.glob("*.tsv"))},
        primary=primary, frequencies=summary, denominator_rows=len(scores), count_rows=len(detail),
        p_checks=len(labels) * sum(n + 1 for n in SCENARIOS), p_matches=len(matches),
        label_rows=len(annotations), joint_matches=[dict(gene=g, comparison_n=n, comparison_carriers=k)
                                                   for (g, n, k), (_, joint) in matches.items() if joint],
        no_p_match={str(n): sorted(g for g in labels if not annotations[g, n][3]) for n in SCENARIOS},
        flt3_primary_count=None,
        whole_percent_sensitivity=[dict(k=k, difference_pp=v[-2], fisher_two_sided_p=v[-1])
                                   for (gene, k), v in sensitivity.items()],
        integer_and_r_tables=len(tables), relative_tolerance=TOL,
        max_java_relative_error=max(match_error, relaxed_error), max_r_relative_error=r_error,
        figure_reproduced=False, patient_assignments_reconstructed=False)
    with (out / "checked.json").open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(f"Checked {len(scores)} denominators, {len(annotations)} labels and {len(tables)} distinct tables.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--workbook", required=True, type=Path)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--out", required=True, type=Path)
    run(parser.parse_args())
