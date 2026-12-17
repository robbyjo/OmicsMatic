# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare independent cohort rank sums to direct label enumeration and SciPy on synthetic data."""
import argparse
import csv
from hashlib import sha256
import itertools
import json
import math
from pathlib import Path
import subprocess
import tempfile
import xml.etree.ElementTree as ET

import numpy as np
import scipy
from scipy import stats

SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11549055.1/PMC11549055.1.xml"
PIN = "ebb601623944632d885da434a8075560aad410860d4137d637bb417d2ebe43c4"


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def u_stat(a, b):
    return sum(1 if x > y else 0.5 if x == y else 0 for x in a for y in b)


def enumerate_labels(a, b, alternative):
    target = u_stat(a, b)
    values = a + b
    null = []
    for indices in itertools.combinations(range(len(values)), len(a)):
        x = [v for i, v in enumerate(values) if i in indices]
        y = [v for i, v in enumerate(values) if i not in indices]
        null.append(u_stat(x, y))
    lo = sum(u <= target for u in null) / len(null)
    hi = sum(u >= target for u in null) / len(null)
    return {"greater": hi, "less": lo, "two-sided": min(1, 2 * min(lo, hi))}[alternative], len(null)


def verify(a, root):
    source = a.source / "r006.xml"
    check(digest(source) == PIN, "Check r006.xml SHA-256")
    body = "".join(ET.parse(source).getroot().itertext())
    check("two-sided Wilcoxon rank-sum" in body and "continuous variables" in body, "R006 methods")
    calls = 0

    def cli(data, *flags, code=0):
        nonlocal calls
        calls += 1
        path, out = root / f"input{calls}.tsv", root / f"result{calls}"
        if data is not None:
            path.write_text(data, encoding="utf-8")
        p = subprocess.run([a.java, "-jar", a.jar, "cohort-ranks", "compare", "--input", path,
                            "--first", "A", "--second", "B", "--out", out, *flags, "--no-config", "--no-log"],
                           cwd=root, capture_output=True, timeout=90)
        check(p.returncode == code, (p.returncode, p.stderr[-600:]))
        if code:
            check((b"SKIP3" if code == 3 else b"FAIL2") in p.stderr, p.stderr[-500:])
            check(not any((out / name).exists() for name in ["tests.tsv", "summaries.tsv"]), "Partial output")
            return
        return read(out / "tests.tsv"), read(out / "summaries.tsv")

    exact, normal, summary_errors = [], [], []
    enumerations = scipy_exact = 0

    def table(data, n):
        lines = ["id\tgroup\t" + "\t".join(data)]
        for i, row in enumerate(zip(*data.values(), strict=True)):
            group = "A" if i < n else "B"
            lines.append(f"p{i}\t{group}\t" + "\t".join(map(str, row)))
        return "\n".join(lines) + "\n"

    def compare(data, n, method, alt, continuity=True):
        nonlocal enumerations, scipy_exact
        rows, summary = cli(table(data, n), "--method", method, "--alternative", alt,
                            "--continuity", str(continuity).lower())
        check([r["variable"] for r in rows] == list(data) and len(summary) == 2 * len(data), "Rows")
        for i, row in enumerate(rows):
            values = data[row["variable"]]
            x, y = [[float(v) for v in part if v not in ("NA", ".", "")] for part in [values[:n], values[n:]]]
            for j, (v, size) in enumerate(((x, n), (y, len(values) - n))):
                record = summary[2*i+j]
                check(int(record["observed"]) == len(v) and int(record["missing"]) == size-len(v), record)
                for field, q in zip(("min","q1","median","q3","max"), (0,0.25,0.5,0.75,1)):
                    if v:
                        summary_errors.append(abs(float(record[field]) - float(np.quantile(v, q))))
                    else:
                        check(record[field] == "NA", record)
            if not x or not y or len(set(x + y)) == 1:
                status = "empty_group" if not x or not y else "all_tied"
                check(row["status"] == status and row["p"] == "NA", row)
                continue
            used = ("exact" if len(x+y) <= 60 else "asymptotic") if method == "auto" else method
            check(row["method"] == used and row["status"] == "ok", row)
            u = u_stat(x, y)
            check(float(row["u_first"]) == u and float(row["u_second"]) == len(x)*len(y)-u, row)
            check(float(row["rank_sum_first"]) == sum(stats.rankdata(x+y)[:len(x)]), row)
            check(float(row["superiority"]) == u/(len(x)*len(y)), row)
            p = float(row["p"])
            if used == "exact":
                check(int(row["assignments"]) == math.comb(len(x+y), len(x)), row)
                if len(x+y) <= 12:
                    ref, ways = enumerate_labels(x, y, alt)
                    check(int(row["assignments"]) == ways, row)
                    exact.append(abs(p-ref))
                    enumerations += 1
                if len(set(x+y)) == len(x+y):
                    ref = stats.mannwhitneyu(x, y, method="exact", alternative=alt).pvalue
                    check(math.isclose(p, ref, rel_tol=1e-12), (p, ref))
                    exact.append(abs(p-ref))
                    scipy_exact += 1
            else:
                ref = stats.mannwhitneyu(x, y, method="asymptotic", alternative=alt,
                                         use_continuity=continuity).pvalue
                normal.append(abs(p-ref))
            check(math.isclose(float(row["neg_log10_p"]), -math.log10(p), abs_tol=1e-12), row)

    small = {"tied": [3, 7, 7, 9, 2, 0, 1, 5, 5, 8], "distinct": [0, 7, 4, 3, 9, 6, 8, 2, 1, 5],
             "incomplete": [2, "NA", ".", 1, 2, 3, 4, "", 4, 6], "constant": [1]*10, "empty": [1]*6 + ["."]*4}
    rng = np.random.default_rng(6)
    large = {"rounded": rng.integers(0, 7, size=87).tolist(), "continuous": rng.normal(size=87).tolist()}
    for alt in ("two-sided", "greater", "less"):
        compare(small, 6, "auto", alt)
        for correction in (True, False):
            compare(large, 34, "auto", alt, correction)
            compare(small, 6, "asymptotic", alt, correction)
    compare({"limit": list(range(60))}, 30, "auto", "two-sided")
    compare({"next": list(range(61))}, 30, "auto", "two-sided")
    # Without tie and continuity correction, SciPy ranksums uses the unadjusted rank-sum variance.
    rows, _ = cli(table({"rounded": large["rounded"]}, 34), "--tie-correction", "false", "--continuity", "false")
    p = stats.ranksums(large["rounded"][:34], large["rounded"][34:]).pvalue
    normal.append(abs(float(rows[0]["p"])-p))
    check(max(exact+normal+summary_errors) < 1e-12, "Tolerance exceeded")
    cli(None, code=3)
    cli("id\tgroup\tx\n1\tA\t1\n1\tB\t3\n", code=2)
    cli(table(small, 6), "--missing", "error", code=2)
    cli(table(large, 34), "--method", "exact", code=2)
    return dict(jar_sha256=digest(a.jar), source=SOURCE, source_sha256=PIN, numpy=np.__version__,
                scipy=scipy.__version__, study_patients_used=False, cli_runs=calls,
                enumerated_tests=enumerations, scipy_exact_tests=scipy_exact,
                scipy_asymptotic_tests=len(normal), summary_values=len(summary_errors),
                max_exact_error=max(exact), max_asymptotic_error=max(normal), max_summary_error=max(summary_errors),
                diagnostics={"missing_input": 3, "duplicate_id": 2, "missing_error": 2, "oversized_exact": 2})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source","java","jar","out"):
        parser.add_argument("--" + key, required=True, type=lambda x: Path(x).absolute())
    args = parser.parse_args()
    check(not args.out.exists(), "Choose a new output")
    with tempfile.TemporaryDirectory(dir=args.out.parent, prefix="rank-check-") as work:
        result = verify(args, Path(work))
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(result)
