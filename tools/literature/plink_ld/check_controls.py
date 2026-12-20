#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check packaged hardcall LD against the PLINK 1.9 binary and table captures.

Pass --archive docs/literature/fuma-ld-core/controls.zip. Only the synthetic
BED/BIM/FAM files and one keep list are materialized. No PLINK runtime required.
"""
import argparse
import hashlib
import io
import json
import math
from pathlib import Path
import struct
import subprocess
import tempfile
import zipfile

ARCHIVE_SHA256 = "a5ec166fef6ce601461003a409af6f267841d69ea69c6544089d93c3c9617250"
REFERENCE = "PLINK v1.9.0 64-bit (27 Sep 2026)"
HEADER = ["CHR_A", "BP_A", "SNP_A", "CHR_B", "BP_B", "SNP_B", "R2"]
ABS = 3e-15
REL = 1e-12


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    value = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            value.update(chunk)
    return value.hexdigest()


def cases():
    # name, member directory, matrix prefix, optional table prefix and filters
    base = "evidence/original-controls-1/"
    for name in ("exhaustive-three", "explicit-keep", "word-63", "word-64",
                 "word-65", "word-129", "word-2504"):
        yield name, base + name + "/", "original", None
    for count in (2, 3, 99999):
        name = f"window-{count}"
        yield name, base + name + "/", "original", ("window", count, 1, "1")
    yield "original-probe", "evidence/original-probe-1/", "original", None
    for samples, floor in ((6, "0.1"), (19, "0.05")):
        yield (f"threshold-{samples}", f"evidence/threshold-probes-1/{samples}/",
               "matrix", ("table", 3, 1000, floor))


def difference(expected, actual, at):
    if math.isnan(expected):
        require(math.isnan(actual), f"{at} expected undefined, got {actual}")
        return 0.0
    require(math.isfinite(expected) and math.isfinite(actual),
            f"{at} expected {expected}, got {actual}")
    error = abs(actual - expected)
    # Same endpoints and numerical tolerance as HardcallLdOriginalTest.
    tolerance = 0.0 if expected in (0.0, 1.0) else ABS + REL * abs(expected)
    require(error <= tolerance, f"{at} expected {expected}, got {actual}, tolerance {tolerance}")
    return error


def matrix_check(name, expected, actual, variants):
    n = len(variants)
    size = n * n * 8
    require(len(expected) == size and len(actual) == size,
            f"{name} expected {size} matrix bytes, got {len(actual)}")
    undefined = 0
    largest = 0.0
    for k, ((x,), (y,)) in enumerate(zip(struct.iter_unpack("<d", expected),
                                        struct.iter_unpack("<d", actual))):
        i, j = divmod(k, n)
        error = difference(x, y, f"{name} cell {i},{j} ({variants[i]},{variants[j]})")
        largest = max(largest, error)
        undefined += int(math.isnan(x))
    return {"variants": n, "matrix_cells": n*n, "undefined_cells": undefined,
            "max_abs_matrix_error": largest}


def table_check(name, expected, actual):
    # Original PLINK uses space padding, while the Java export is TSV.
    left = [line.split() for line in expected.decode("ascii").splitlines() if line.strip()]
    right = [line.split("\t") for line in actual.decode("utf-8").splitlines()]
    require(left and right and left[0] == right[0] == HEADER, f"{name} unexpected table header")
    require(len(left) == len(right),
            f"{name} expected {len(left)-1} pairs, got {len(right)-1}")
    largest = 0.0
    for k, (ref, row) in enumerate(zip(left[1:], right[1:]), 1):
        require(len(ref) == len(row) == 7 and ref[:6] == row[:6],
                f"{name} pair {k} expected {ref[:6]}, got {row[:6]}")
        largest = max(largest, difference(float(ref[6]), float(row[6]), f"{name} pair {k}"))
    return {"table_rows": len(right)-1, "max_abs_table_error": largest}


def run(command, directory, mode, options):
    dest = directory / mode
    args = [*command, "--format", mode, "--stat", "r2", *options,
            "--out", str(dest), "--no-log", "--no-config"]
    process = subprocess.run(args, cwd=directory, capture_output=True, timeout=180)
    if process.returncode != 0:
        diagnostic = (process.stdout + process.stderr).decode("utf-8", errors="replace")
        raise RuntimeError(f"{directory.name} {mode} exited {process.returncode}\n{diagnostic[-2000:]}")
    return (dest / ("plink.ld.bin" if mode == "square" else "plink.ld")).read_bytes()


def check(archive, command, root):
    results = {}
    for name, folder, matrix, table in cases():
        directory = root / name
        directory.mkdir()
        prefix = directory / "input"
        cmd = [*command, "--bfile", str(prefix)]
        for ext in ("bed", "bim", "fam"):
            prefix.with_suffix("." + ext).write_bytes(archive.read(folder + "input." + ext))
        if name == "explicit-keep":
            keep = prefix.with_suffix(".keep")
            keep.write_bytes(archive.read(folder + "input.keep"))
            cmd.extend(["--keep", str(keep)])
        variants = [line.split()[1] for line in prefix.with_suffix(".bim").read_text().splitlines()]
        log = archive.read(folder + matrix + ".log").decode("ascii")
        require(log.startswith(REFERENCE) and "--r2 square bin" in log,
                f"{name} wrong original matrix command or release")
        actual = run(cmd, directory, "square", ["--encoding", "bin"])
        expected = archive.read(folder + matrix + ".ld.bin")
        stats = matrix_check(name, expected, actual, variants)
        stats["archive_directory"] = folder
        if table:
            label, count, kb, floor = table
            opts = ["--ld-window", str(count), "--ld-window-kb", str(kb),
                    "--ld-window-r2", floor]
            source = archive.read(folder + label + ".log").decode("ascii")
            lines = [line.strip() for line in source.splitlines()]
            require(source.startswith(REFERENCE) and "--r2" in lines and
                    all(f"{key} {value}" in lines for key, value in zip(opts[::2], opts[1::2])),
                    f"{name} wrong original table command or release")
            actual = run(cmd, directory, "table", opts)
            stats.update(table_check(name, archive.read(folder + label + ".ld"), actual))
            stats.update(ld_window=count, ld_window_kb=kb, ld_window_r2=float(floor))
        results[name] = stats
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "archive", "report"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    require(not args.report.exists(), f"Choose a new report path: {args.report}")
    jar = args.jar.resolve(strict=True)
    jar_hash = digest(jar)
    raw = args.archive.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == ARCHIVE_SHA256, "Unexpected PLINK controls archive")
    command = [str(args.java.resolve(strict=True)), "-jar", str(jar), "plink-tools", "--task", "ld"]
    with zipfile.ZipFile(io.BytesIO(raw)) as archive, tempfile.TemporaryDirectory(prefix="ld check ") as d:
        results = check(archive, command, Path(d))
    require(digest(jar) == jar_hash, "JAR changed during verification")
    totals = {key: sum(case.get(key, 0) for case in results.values())
              for key in ("matrix_cells", "undefined_cells", "table_rows")}
    require(len(results) == 13 and totals == dict(matrix_cells=7601, undefined_cells=3327, table_rows=26),
            f"Incomplete reference comparison: {totals}")
    report = {"status": "PASS", "reference": REFERENCE, "jar_sha256": jar_hash,
              "archive_sha256": ARCHIVE_SHA256, "stat": "r2", "cases": results, **totals,
              "absolute_tolerance": ABS, "relative_tolerance": REL, "exact_zero_and_one": True,
              "max_abs_matrix_error": max(r["max_abs_matrix_error"] for r in results.values()),
              "max_abs_table_error": max(r.get("max_abs_table_error", 0) for r in results.values())}
    with args.report.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print("PASS", totals, args.report)


if __name__ == "__main__":
    main()
