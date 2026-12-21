#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Replay packaged shaPRS against newly computed R controls."""
import argparse
import hashlib
import json
import math
import subprocess
from pathlib import Path


def read(path):
    with path.open(encoding="utf8") as src:
        fields = next(src).split()
        assert len(fields) == len(set(fields))
        return [dict(zip(fields, row.split(), strict=True)) for row in src if row.strip()]


def index(path):
    rows = read(path)
    keyed = {r["SNP"]: r for r in rows}
    assert len(keyed) == len(rows) > 0
    return keyed


def digest(path):
    with path.open("rb") as data:
        return hashlib.file_digest(data, "sha256").hexdigest()


def verify(java, jar, oracle, out):
    out.mkdir()
    counts, errors = {}, {}
    inputs = {}
    command = [java, "-jar", jar, "shaprs"]

    def run(key, op, *args):
        dest = out / key
        job = subprocess.run([*command, op, *args, "--out", dest, "--no-config", "--no-log"],
                             capture_output=True, timeout=180)
        assert job.returncode == 0, (key, job.stdout[-400:], job.stderr[-600:])
        return dest

    def check(key, x, y, tol):
        a, b = float(x), float(y)
        assert math.isfinite(a) and math.isfinite(b)
        delta = abs(a-b)
        errors[key] = max(errors.get(key, 0), delta)
        assert delta <= tol, (key, a, b, delta, tol)

    cases = dict(toy=[], missing=[], common=["--use-proximal-for-missing", "false"], large=[],
                 overlap=["--rho", ".2418"], reverse=["--rho", ".2418"], orient=[], mixed=[],
                 same_strand=["--discard-ambiguous", "false", "--use-proximal-for-missing", "false"],
                 ibd=["--rho", ".2418", "--hapmap3", oracle / "hm"])
    for name, flags in cases.items():
        data = oracle / name
        a, b = (oracle / "ibd-a", oracle / "ibd-b") if name == "ibd" else (data / "a", data / "b")
        inputs[name] = [digest(a), digest(b)]
        folder = run(name, "ibd" if name == "ibd" else "blend", "--proximal", a, "--adjunct", b, *flags)
        expected, actual = index(data / "expected_SNP_lFDR"), index(folder / "weights.tsv")
        assert expected.keys() == actual.keys(), name
        counts[name] = {"weights": len(expected)}
        for snp, row in expected.items():
            fitted = actual[snp]
            check("Q", row["Qval"], fitted["Qval"], 1e-10)
            check("Phet", math.erfc(math.sqrt(float(row["Qval"])/2)), fitted["Phet"], 1e-12)
            check("lfdr", row["lFDR"], fitted["lFDR"], 1e-10)
        for kind in ("meta", "shaprs"):
            exp, got = index(data / ("expected_" + kind)), index(folder / (kind + ".tsv"))
            assert list(exp) == list(got), (name, kind, len(exp), len(got))
            counts[name][kind] = len(exp)
            for snp, row in exp.items():
                x = got[snp]
                for col in ("chr", "pos", "SNP", "A1", "A2", "Freq1.Hapmap"):
                    assert row[col] == x[col], (name, snp, col, row[col], x[col])
                for col, tol in (("b", 1e-10), ("se", 1e-10), ("p", 1e-10), ("N", 0)):
                    check(kind+"_"+col, row[col], x[col], 1e-11 if kind == "meta" and tol else tol)
    selected = index(out / "ibd/selection.tsv")
    first = {}
    for chrom in (1, 2, 3):
        first.update(index(oracle / f"screen{chrom}/expected_SNP_lFDR"))
    hm = set((oracle / "hm").read_text().splitlines())
    assert len(selected) == len(first) == 528
    for snp, row in first.items():
        check("screen_lfdr", selected[snp]["lFDR"], row["lFDR"], 1e-10)
        assert selected[snp]["hapmap3"] == str(snp in hm).lower()
        assert selected[snp]["selected"] == str(snp in hm or float(row["lFDR"]) < 1).lower()
    assert counts["ibd"]["weights"] == 399
    assert len(read(out / "ibd/fits.tsv")) == 4
    matrix = run("ld", "ld", "--weights", out / "orient/weights.tsv",
                 "--ld-a", oracle / "ld-a", "--ld-b", oracle / "ld-b")
    exp, got = index(oracle / "expected-ld"), index(matrix / "ld.tsv")
    assert list(exp) == list(got) and len(got) == 20
    for snp, row in exp.items():
        assert list(row) == list(got[snp]) == ["SNP", *exp]
        for col in exp:
            check("ld", row[col], got[snp][col], 1e-10)
    rho = run("rho", "rho", "--cases-a", "5400", "--controls-a", "10308", "--cases-b", "4647",
              "--controls-b", "10308", "--shared-controls", "10308")
    check("rho", read(oracle / "expected-rho")[0]["rho"], read(rho / "rho.tsv")[0]["rho"], 1e-14)
    return dict(status="PASS", cases=counts, max_abs_error=errors, input_sha256=inputs,
                ibd_screened=len(first), ld_cells=400, jar_sha256=digest(jar),
                matched_weights=sum(r["weights"] for r in counts.values()),
                output_rows_per_table=sum(r["shaprs"] for r in counts.values()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--java", default="java")
    for key in ["jar", "oracle", "out"]:
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    report = verify(args.java, args.jar.resolve(), args.oracle.resolve(), args.out.resolve())
    (args.out / "comparison.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf8")
    print(report["max_abs_error"])
