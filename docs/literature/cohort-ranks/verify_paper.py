"""Aggregate-only R006 two-sided Fisher controls and publication differences."""
import argparse
from collections import Counter
import csv
from decimal import Decimal, ROUND_HALF_UP
from fractions import Fraction
import hashlib
import io
import json
from math import comb, isclose
from pathlib import Path
import re
import subprocess
import tempfile
import urllib.request

import openpyxl
import scipy
from scipy.stats import fisher_exact

ARTICLE = "https://pmc.ncbi.nlm.nih.gov/articles/PMC11549055/"
URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/41588_2024_1929_MOESM4_ESM.xlsx"
EXPECTED_SHA256 = "5dbac2d16aae9e0f08f8044d2744fc8bf5dc2a7eb36930c6d3a1d096c7273a06"


def check(test, message):
    if not test:
        raise ValueError(message)


def workbook():
    buffer = io.BytesIO()
    digest = hashlib.sha256()
    with urllib.request.urlopen(URL, timeout=60) as stream:
        while chunk := stream.read(65536):
            check(buffer.tell() + len(chunk) <= 1_000_000, "Oversize R006 supplement")
            buffer.write(chunk)
            digest.update(chunk)
    check(digest.hexdigest() == EXPECTED_SHA256, "R006 supplement hash changed")
    buffer.seek(0)
    return openpyxl.load_workbook(buffer, read_only=True, data_only=True, keep_links=False)


def totals(cell):
    match = re.fullmatch(r"\(n=(\d+)\)", cell.strip())
    check(match, "Check sample size field")
    return int(match[1])


def count(cell):
    match = re.fullmatch(r"(\d+)\s*\((\d+)\)", cell.strip())
    check(match, "Expected count and integer percentage")
    return tuple(map(int, match.groups()))


def extract(book):
    tests = []
    percent_differences = {}

    def add(sheet, location, endpoint, comparison, table, p, basis):
        check(all(x >= 0 for x in table) and sum(table) > 0, "Invalid contingency table")
        tests.append({"table": sheet, "cell": location, "endpoint": endpoint,
                      "comparison": comparison, "basis": basis, "counts": table, "published": str(p)})

    def audit(sheet, cell, value, printed, total):
        rounded = int((Decimal(100 * value) / total).to_integral_value(rounding=ROUND_HALF_UP))
        if rounded != printed:
            key = f"S{sheet}.{cell}"
            percent_differences[key] = {"numerator": value, "denominator": total,
                                        "printed_percent": printed, "rounded_percent": rounded}

    # Rows with both mutually exclusive levels and a reported p-value.
    for sheet, header_rows in [(8, [25, 32, 35, 38, 41, 44, 47]), (15, [5, 9])]:
        data = list(book.worksheets[sheet-1].values)
        for h in header_rows:
            header = data[h-1]
            counts = []
            for j in (1, 2):
                pair = [count(data[k][j]) for k in (h, h+1)]
                n = sum(x for x, _ in pair)
                limit = totals(header[j] if sheet == 15 else data[2][j])
                check(n <= limit and (sheet == 8 or n == limit), "Inconsistent complete-case size")
                for i, (x, pct) in enumerate(pair):
                    audit(sheet, "BC"[j-1] + str(h+1+i), x, pct, n)
                    counts.append(x)
            endpoint = header[0].split(",")[0].strip() if sheet == 8 else data[h-2][0].strip() + " (iScore)"
            add(sheet, f"D{h}", endpoint, "Black vs White", counts, header[3], "explicit category counts")

    # For relapse, only patients reaching complete remission are at risk.
    for sheet, first, marker in [(10, 6, "NPM1"), (11, 6, "NRAS"), (13, 5, "IDH1/2")]:
        data = list(book.worksheets[sheet-1].values)
        columns = [1, 2, 4]
        n = [totals(data[3][j]) for j in columns]
        endpoints = ["Early death", "Complete remission", "Relapse"]
        for h, endpoint in enumerate(endpoints, first):
            row = data[h-1]
            check(row[0].startswith(endpoint), f"Unexpected row in Table {sheet}")
            pairs = [count(row[j]) for j in columns]
            groups = []
            for i, (x, pct) in enumerate(pairs):
                audit(sheet, "BCE"[i] + str(h), x, pct, n[i])
                groups.append([x, n[i]-x])
            for col, left, right, comparison in [("D", 0, 1, "Black vs White"),
                                                  ("F", 0, 2, "Black vs ELN adverse"),
                                                  ("G", 1, 2, "White vs ELN adverse")]:
                add(sheet, col + str(h), marker + " " + endpoint, comparison,
                    groups[left] + groups[right], row[ord(col)-ord("A")],
                    "complete remission denominators" if endpoint == "Relapse" else "column n")
            if endpoint == "Complete remission":
                n = [x for x, _ in pairs]
    check(len(tests) == 36, "Expected 36 aggregate comparisons")
    return tests, percent_differences


def exact(a, b, c, d):
    """Two-sided probability ordering with integer hypergeometric weights."""
    first_row, second_row, yes = a+b, c+d, a+c
    observed = comb(first_row, a)*comb(second_row, c)
    weights = [comb(first_row, x)*comb(second_row, yes-x)
               for x in range(max(0, yes-second_row), min(first_row, yes)+1)]
    return Fraction(sum(x for x in weights if x <= observed), sum(weights))


def agrees(p, reported):
    if reported.startswith("<"):
        return p < Fraction(reported[1:])
    # The numeric General cells discard trailing zeros. Use a minimum of two decimals.
    digits = max(2, -Decimal(reported).as_tuple().exponent)
    base = 10**digits
    return int(p*base + Fraction(1, 2)) == Fraction(reported)*base


def jar_hash(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def java_results(args, tests):
    with tempfile.TemporaryDirectory(dir=args.source) as tmp:
        root = Path(tmp)
        counts = root / "aggregate.tsv"
        with counts.open("x", encoding="utf8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t")
            writer.writerow(["a", "b", "c", "d"])
            writer.writerows(t["counts"] for t in tests)
        out = root / "analysis"
        cmd = [args.java, "-jar", args.jar, "study-stats", "fisher", "--counts", "a,b,c,d",
               "--input", counts, "--out", out, "--no-config", "--no-log"]
        proc = subprocess.run(cmd, cwd=root, capture_output=True, timeout=90)
        check(proc.returncode == 0, ("Java exited unsuccessfully", proc.returncode, proc.stderr[-800:]))
        check(not (out / "WARNINGS.md").exists(), "Unexpected Java warning")
        with (out / "results.tsv").open(encoding="utf8", newline="") as stream:
            records = csv.DictReader(stream, delimiter="\t")
            check(records.fieldnames == ["row", "a", "b", "c", "d", "p"], "Unexpected Fisher schema")
            for i, (record, t) in enumerate(zip(records, tests, strict=True), 1):
                check(int(record["row"]) == i and [int(record[c]) for c in "abcd"] == t["counts"],
                      f"Fisher row or counts changed at row {i}")
                t["java"] = float(record["p"])


def compare(tests):
    tally = Counter()
    differences = []
    max_abs = {"java": 0., "scipy": 0.}
    max_rel = {"java": 0., "scipy": 0.}
    pair_abs = 0.
    for t in tests:
        where = f"S{t['table']}.{t['cell']}"
        a, b, c, d = t["counts"]
        ref = exact(a, b, c, d)
        t["exact"] = float(ref)
        t["scipy"] = float(fisher_exact([[a, b], [c, d]], alternative="two-sided").pvalue)
        for key in ("java", "scipy"):
            p = t[key]
            check(0 < p <= 1 and isclose(p, t["exact"], rel_tol=1e-10, abs_tol=0.0),
                  f"{key} disagrees with exact integer weights at {where}")
            delta = abs(p-t["exact"])
            max_abs[key] = max(max_abs[key], delta)
            max_rel[key] = max(max_rel[key], delta/t["exact"])
            check(agrees(Fraction(p), t["published"]) == agrees(ref, t["published"]),
                  f"{key} disagrees about the publication comparison at {where}")
        pair_abs = max(pair_abs, abs(t["scipy"]-t["java"]))
        if not agrees(ref, t["published"]):
            t["comparison_result"] = "different"
            differences.append(where)
        else:
            t["comparison_result"] = "below_bound" if t["published"].startswith("<") else "rounded_match"
        tally[t["comparison_result"]] += 1
    return {"tests": len(tests), "publication": dict(tally), "different": differences,
            "max_abs_error_from_exact": max_abs, "max_rel_error_from_exact": max_rel,
            "max_abs_java_vs_scipy": pair_abs}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for opt in ["source", "java", "jar", "out"]:
        parser.add_argument("--"+opt, required=True, type=lambda s: Path(s).absolute())
    args = parser.parse_args()
    check(not args.out.exists(), "Choose a new output JSON file")
    check(args.source.is_dir(), "Supply a writable temporary directory with --source")
    pin = jar_hash(args.jar)
    book = workbook()
    try:
        tests, pct = extract(book)
    finally:
        book.close()
    java_results(args, tests)
    check(jar_hash(args.jar) == pin, "The JAR changed during verification")
    summary = compare(tests)
    check(summary["different"] == ["S8.D25"] and list(pct) == ["S13.B5"],
          "Unexpected set of differences against the pinned publication")
    report = {"article": ARTICLE, "workbook": URL, "workbook_sha256": EXPECTED_SHA256,
              "jar_sha256": pin, "scipy": scipy.__version__, "openpyxl": openpyxl.__version__,
              "command": "study-stats fisher --counts a,b,c,d",
              "scope": "Published 2x2 aggregates only. Supplementary Tables 8, 10, 11, 13 and 15.",
              "comparison_rule": "Two-sided Fisher probability ordering. Numeric p rounded half up to at least two decimal places. Strict bounds tested literally.",
              "summary": summary, "percentage_differences": pct, "comparisons": tests,
              "warnings": ["S8.D25 reports 0.99. Published complete cases give 1.0.",
                           "S13.B5 reports 16%. The count 2/13 rounds to 15%."]}
    with args.out.open("x", encoding="utf8") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print("PASS. All 36 Java and SciPy results agree with exact integer-weight tests.")
    print("WARNING. Two published discrepancies remain. See summary and percentage_differences in the JSON.")
    for warning in report["warnings"]:
        print("WARNING.", warning)
    print(json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
