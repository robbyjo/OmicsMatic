# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify a packaged conditional analysis against base R and public study tables."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

from studies import studies

INPUTS = {
    "risk.RData": ("21fff945c2ccfa20a52403d679da552c517eb5d379f27ee1d663085894e60f25",
                   "https://raw.githubusercontent.com/AnnaFurtjes/genomicPCA/87b3d2e3948d0fca43bd98116b7bbf6e43bf3253/data/risk_taking_stand.RData"),
    "P125.xlsx": ("f95d20495dbc03cf58f9b70cba02ac23e0dbe2e21cca519dd92223dca65976a8",
                  "https://pmc-oa-opendata.s3.amazonaws.com/PMC12695632.1/41588_2025_2396_MOESM4_ESM.xlsx"),
    "P140.xlsx": ("3cf2a733d24e4cc5a7a7c182fb98e41d6c855bdbfe480bd1cc8277e7ebf40929",
                  "https://pmc-oa-opendata.s3.amazonaws.com/PMC12695639.1/41588_2025_2391_MOESM4_ESM.xlsx"),
    "R022.xlsx": ("2e179171c6b1dc39c7ac617f7f1281cc4c0faa6443a064b65abb0b16a9a03bb8",
                  "https://pmc-oa-opendata.s3.amazonaws.com/PMC11634775.1/41586_2024_8217_MOESM4_ESM.xlsx"),
}
FIELDS = ("estimate", "se", "z", "p", "lower", "upper")
SOURCE = Path(__file__).resolve().parent
FIXTURES = SOURCE.parent / "genomicsem_workflow" / "fixtures"


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def compare(actual, expected):
    def index(table):
        data = {tuple(row[s] for s in ("panel", "statistic", "trait", "other", "target")): row for row in table}
        assert len(data) == len(table) == 397
        return data
    a, b = index(actual), index(expected)
    assert a.keys() == b.keys()
    checks = {}
    for key, row in b.items():
        case = checks.setdefault(key[0], {"rows": 0, "max_scaled_error": dict.fromkeys(FIELDS, 0.)})
        case["rows"] += 1
        for field in FIELDS:
            x, y = float(a[key][field]), float(row[field])
            error = abs(x - y) / max(1., abs(y))
            assert math.isfinite(x) and math.isfinite(y) and error < 1e-10, (key, field, x, y)
            if field == "p" and y > 1e-290:
                assert abs(x-y) / y < 1e-8, (key, field, x, y)
            case["max_scaled_error"][field] = max(error, case["max_scaled_error"][field])
    assert set(checks) == {"basic4", "cholesky2", "hierarchical6", "nonperfect4",
                           "regression3", "risk", "risk_permuted"}
    return checks


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions for this verifier")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    root = args.out.resolve()
    data = args.inputs.resolve()
    for name, (digest, url) in INPUTS.items():
        path = data / name
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Supply the pinned file {path} from {url}. Expected SHA-256 {digest}")
    root.mkdir(parents=True, exist_ok=False)
    reference = root / "reference"
    subprocess.run([args.rscript, "--vanilla", SOURCE / "reference.R", data, FIXTURES, reference],
                   cwd=root, check=True)
    negative = {}

    def invoke(name, *options, expected=0, first="A", second="B"):
        dest = root / name
        cmd = [args.java, "-jar", args.jar.resolve(), "genomicsem-tools", "conditional",
               "--first", first, "--second", second, *options, "--out", dest]
        p = subprocess.run(cmd, cwd=root, capture_output=True, text=True)
        assert p.returncode == expected, (name, p.returncode, p.stderr[-1500:])
        assert json.loads((dest / "analysis-status.json").read_text())["exit_code"] == expected
        warnings = (dest / "WARNINGS.md").read_text(encoding="utf-8")
        if expected:
            marker = {2: "FAIL2", 3: "SKIP3"}[expected]
            assert marker in warnings and marker in p.stderr and not list(dest.glob("*.tsv"))
            negative[name] = expected
            return
        assert "causality" in warnings and "causality" in p.stderr
        return rows(dest / "estimates.tsv")

    result = invoke("regressions", "--panels", reference / "panels.tsv")
    cases = compare(result, rows(reference / "reference.tsv"))
    example = invoke("example", "--covariance", FIXTURES / "regression3/S.tsv",
                     "--sampling", FIXTURES / "regression3/V.tsv", first="T1", second="T2")
    assert len(example) == 37
    example = {r["trait"]: {field: float(r[field]) for field in FIELDS}
               for r in example if r["statistic"] == "beta"}
    assert set(example) == {"T1", "T2"}

    def point(name, path):
        table = invoke(name, "--panels", path, "--point-only", "true")
        assert all(row[field] == "NA" for row in table for field in FIELDS[1:])
        assert "Point estimates only" in (root / name / "WARNINGS.md").read_text(encoding="utf-8")
        return table

    work = root / "study-inputs"
    work.mkdir()
    checks = studies(data, work, point)
    panel = reference / "panels.tsv"
    invoke("overspecified", "--panels", panel, "--point-only", "true", expected=2)
    invoke("mixed", "--panels", panel, "--covariance", "invalid", expected=2)
    duplicate = reference / "duplicate.tsv"
    duplicate.write_bytes(panel.read_bytes() + panel.read_bytes().splitlines(keepends=True)[1])
    invoke("duplicates", "--panels", duplicate, expected=2)
    invoke("no_variance", "--covariance", "missing", expected=2)
    invoke("no_manifest", "--panels", "absent", expected=3)
    invoke("missing_v", "--covariance", FIXTURES / "regression3/S.tsv", "--sampling", "absent",
           expected=3, first="T1", second="T2")
    incomplete = reference / "incomplete.tsv"
    incomplete.write_bytes(panel.read_bytes() + b"extra\tabsent\tabsent\n")
    invoke("last_missing", "--panels", incomplete, expected=3)
    report = dict(cases=cases, studies=checks, example=example, negative=negative,
                  inputs={name: dict(sha256=val[0], url=val[1]) for name, val in INPUTS.items()})
    (root / "comparison.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("Checked 397 reference estimates and three published tables. See comparison.json for discrepancies.")


if __name__ == "__main__":
    main()
