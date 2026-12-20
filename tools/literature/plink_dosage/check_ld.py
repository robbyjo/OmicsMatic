#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify PLINK 2 dosage LD via direct replay, variant ordering and integer moments.

Uses the repository's synthetic fixtures, an already installed PLINK 2 and
the packaged Java command. Writes one aggregate JSON report on success.
"""
import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path
import struct
import subprocess
import tempfile

SCALE = 16384
TOLERANCE = 2e-12
VCFS = {
    "beagle54": ("src/test/resources/org/jlinalg/genetics/beagle-reference/5.4-impute.vcf.gz",
                 "c19590418ea7da8cc1b73d6fabe072a82dcf7f9fad79a9dcc75189877d363be2"),
    "fastqtl": ("tools/literature/fastqtl_workflow/fixtures/DS/genotypes.vcf.gz",
                "0b9881b94c60eef5fca372027b0c2b497b036521bebf1de6cd7416a3fbf71585"),
}
BGEN = ("src/test/resources/regenie/example.bgen",
        "514fad37a5f9a575d2077130cedd74bffb88e37d150686175978960b9253f814")


def require(ok, why):
    if not ok:
        raise ValueError(why)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def execute(command, folder):
    result = subprocess.run(command, cwd=folder, capture_output=True, timeout=300)
    if result.returncode:
        raise RuntimeError(f"Exit {result.returncode} from {command[0]} in {folder.name}\n"
                           f"{result.stdout[-700:]!r}\n{result.stderr[-1000:]!r}")


def dosage_rows(path):
    ids, rows = [], []
    fractional = fallback = missing = 0
    with gzip.open(path, "rt", encoding="ascii") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            keys = fields[8].split(":")
            require("," not in fields[4] and "DS" in keys and "GT" in keys, "Expected biallelic GT and DS")
            ids.append(fields[2])
            row = []
            for sample in fields[9:]:
                data = dict(zip(keys, sample.split(":")))
                if data.get("DS", ".") == ".":
                    gt = data["GT"].replace("|", "/").split("/")
                    if "." in gt:
                        row.append(None)
                        missing += 1
                        continue
                    require(len(gt) == 2 and set(gt) <= {"0", "1"}, "Expected diploid biallelic calls")
                    value = sum(map(int, gt)) * SCALE
                    fallback += 1
                else:
                    ds = float(data["DS"])
                    require(0 <= ds <= 2, "DS outside [0,2]")
                    value = int(ds * SCALE + 0.5)
                fractional += value % SCALE != 0
                row.append(value)
            rows.append(row)
    require(ids and len(ids) == len(set(ids)) and fractional > 0, "Need unique IDs and fractional dosages")
    require(len({len(r) for r in rows}) == 1, "Sample count mismatch")
    return ids, rows, dict(samples=len(rows[0]), fractional=fractional, gt_fallback=fallback, missing=missing)


def expected_matrix(rows, major, squared):
    """Pairwise deletion with exact integer centered products and a single final division."""
    values = []
    for row in rows:
        valid = [x for x in row if x is not None]
        # Counting ALT instead of REF at every site leaves every correlation unchanged.
        reverse = major and sum(valid) > SCALE * len(valid)
        values.append([None if x is None else (2 * SCALE - x if reverse else x) for x in row])
    for left in values:
        result = []
        for right in values:
            n = sx = sy = sxx = sxy = syy = 0
            for x, y in zip(left, right):
                if x is None or y is None:
                    continue
                n += 1
                sx += x
                sy += y
                sxx += x*x
                sxy += x*y
                syy += y*y
            den = (n*sxx - sx*sx)*(n*syy - sy*sy)
            num = n*sxy - sx*sy
            if den == 0:
                result.append(math.nan)
            elif squared:
                result.append(num*num/den)
            else:
                result.append(num/math.sqrt(den))
        yield result


def compare(wrapped, direct, ids, rows, order, stat):
    suffix = ".unphased.vcor" + ("1" if stat == "r" else "2") + ".bin"
    left, right = (Path(str(prefix)+suffix) for prefix in (wrapped, direct))
    vars1, vars2 = (Path(str(p)+".vars") for p in (left, right))
    require(vars1.read_bytes() == vars2.read_bytes(), "Ordered variant file differs from direct PLINK 2")
    require(vars1.read_text(encoding="ascii").splitlines() == ids, "PLINK 2 variant order differs from input")
    n = len(ids)
    require(left.stat().st_size == right.stat().st_size == 8*n*n, "Wrong matrix dimensions")
    require(sha(left) == sha(right), "Adapter and original matrix bytes differ")
    oracle = expected_matrix(rows, order == "major", stat == "r2") if rows is not None else None
    read = struct.Struct(f"<{n}d")
    undefined = negative = 0
    largest = 0.
    with left.open("rb") as f:
        for i in range(n):
            actual = read.unpack(f.read(read.size))
            expected = next(oracle) if oracle is not None else None
            for j, v in enumerate(actual):
                if math.isnan(v):
                    if expected is not None:
                        require(math.isnan(expected[j]), f"Unexpected undefined LD at {ids[i]}, {ids[j]}")
                    undefined += 1
                    continue
                require(math.isfinite(v) and (-1 if stat == "r" else 0) <= v <= 1, "Invalid correlation")
                negative += v < 0
                if expected is not None:
                    diff = abs(v-expected[j])
                    if not diff <= TOLERANCE:
                        raise ValueError(f"{order} {stat} {ids[i]},{ids[j]}: {v} vs {expected[j]}")
                    largest = max(largest, diff)
    require(undefined < n*n, "No finite LD values")
    return dict(stat=stat, allele_order=order, variants=n, cells=n*n, undefined=undefined, negative=negative,
                matrix_sha256=sha(left), vars_sha256=sha(vars1), direct_byte_identical=True,
                independent_cells=n*n if oracle is not None else 0,
                max_abs_error=largest if oracle is not None else None)


def check(name, source, work, command, plink):
    folder = work/name
    folder.mkdir()
    base = [plink, "--threads", "1"]
    if name == "regenie":
        ids = [str(i) for i in range(1, 1001)]
        rows, result = None, dict(samples=500)
        flags = ["--bgen", source, "--ref-mode", "ref-first"]
        original = ["--bgen", source, "ref-first"]
    else:
        ids, rows, result = dosage_rows(source)
        flags = ["--vcf", source, "--dosage", "DS"]
        original = ["--vcf", source, "dosage=DS"]
    execute([*base, *original, "--autosome", "--make-pgen", "--out", "imported"], folder)
    result.update(source_sha256=sha(source), matrices={})
    cases = [("r", "ref")] if rows is None else [("r", "ref"), ("r", "major"), ("r2", "ref")]
    for stat, order in cases:
        label = stat+"-"+order
        out = folder/label
        control = folder/("direct-"+label)
        execute([*command, *flags, "--stat", stat, "--allele-order", order, "--out", out,
                 "--no-log", "--no-config"], folder)
        order_flags = ["ref-based"] if order == "ref" else []
        execute([*base, "--pfile", "imported", "--"+stat+"-unphased", "square", "bin",
                 *order_flags, "--out", control], folder)
        result["matrices"][label] = compare(out/"panel", control, ids, rows, order, stat)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "home", "repo", "report"):
        parser.add_argument("--"+key, required=True, type=Path)
    a = parser.parse_args()
    require(not a.report.exists(), "Choose a new report path")
    java, jar, home, repo = (p.resolve(strict=True) for p in (a.java, a.jar, a.home, a.repo))
    plink = home/"plink2/plink2.exe"
    lock = json.loads((repo/"tools/literature/plink-runtime-lock.json").read_text(encoding="utf8"))
    phash = lock["archives"]["plink2"]["members"]["plink2.exe"]
    require(sha(plink) == phash, "Unexpected PLINK 2 executable")
    jhash = sha(jar)
    command = [java, "-jar", jar, "plink-tools", "--task", "dosage", "--operation", "ld", "--home", home]
    cases = {}
    with tempfile.TemporaryDirectory(prefix="dosage LD ") as tmp:
        for name, (relative, digest) in {**VCFS, "regenie": BGEN}.items():
            path = repo/relative
            require(sha(path) == digest, f"Changed fixture {relative}")
            cases[name] = check(name, path, Path(tmp), command, plink)
            require(sha(path) == digest, f"Input changed during validation {relative}")
    require(sha(jar) == jhash and sha(plink) == phash, "Runtime changed")
    matrices = [m for case in cases.values() for m in case["matrices"].values()]
    report = dict(status="PASS", jar_sha256=jhash, plink_sha256=phash, fixture="synthetic",
                  plink_version=lock["engines"]["plink2"]["version_stdout"], cases=cases,
                  matrix_cells=sum(m["cells"] for m in matrices), matrices=len(matrices),
                  independent_cells=sum(m["independent_cells"] for m in matrices),
                  max_abs_error=max(m["max_abs_error"] for m in matrices if m["independent_cells"]),
                  tolerance=TOLERANCE)
    with a.report.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, sort_keys=True, indent=2, allow_nan=False)
        f.write("\n")
    print("PASS", report["matrix_cells"], report["independent_cells"], report["max_abs_error"])


if __name__ == "__main__":
    main()
