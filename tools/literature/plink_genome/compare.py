#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native pairwise IBD reports with PLINK 1.9 on synthetic BED cohorts."""

import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile


SEED = 20261224
IDS = ("FID1", "IID1", "FID2", "IID2")
COUNTS = ("IBS0", "IBS1", "IBS2", "HOMHOM", "HETHET")
FLOATS = ("Z0", "Z1", "Z2", "PI_HAT", "DST", "PPC", "RATIO")
FIELDS = set(IDS + COUNTS + FLOATS + ("N", "STATUS", "FLAG"))
CASES = {
    "default": {},
    "unbounded": {"mode": "unbounded"},
    "nudge": {"mode": "nudge"},
    "families": {"nonfounders": "yes", "cutoff": "0.1875", "boundary": "gt"},
    "subset": {"keep": "keep.txt", "cutoff": "0.25", "boundary": "gt"},
    "window": {"ppc-gap": "250000", "cutoff": "0.125", "boundary": "gt"},
    "range": {"min": "0.125", "max": "0.5", "mode": "bounded", "nonfounders": "no"},
    "p175": {"cutoff": "0.185", "boundary": "gt"},
    "strict": {"cutoff": "1", "boundary": "gt"},
    "inclusive": {"cutoff": "1", "boundary": "ge"},
    "no_overlap": {},
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src, "sha256").hexdigest()


def generate(root, empty=False):
    """Write variant-major PLINK files. All individuals and calls are synthetic."""
    rng = random.Random(SEED)
    samples = []
    for f in range(4):
        samples.extend((f"F{f}", iid, *parents, sex) for iid, parents, sex in (
            ("father", ("0", "0"), 1), ("mother", ("0", "0"), 2),
            ("son", ("father", "mother"), 1), ("daughter", ("father", "mother"), 2)))
    samples.extend((f"U{i}", "sample", "0", "0", 1 + i % 2) for i in range(15))
    samples.extend((name, "sample", "0", "0", 1) for name in ("clone", "hom", "het"))
    if empty:
        samples.append(("empty", "sample", "0", "0", 2))
    chosen = [s[:2] for j, s in enumerate(samples) if j < 12 or (j >= 16 and j % 3)]
    (root / "keep.txt").write_bytes("".join(f"{f} {i}\n" for f, i in reversed(chosen)).encode())
    fam = "".join(" ".join(map(str, s)) + f" {1 + j % 2}\n" for j, s in enumerate(samples))
    (root / "data.fam").write_bytes(fam.encode())
    bim = []
    bed = bytearray(b"\x6c\x1b\x01")
    missing = eligible = 0
    for chrom in range(1, 23):
        pos = 0
        for j in range(100):
            pos += rng.choice((100, 175000, 250000, 499999, 500000, 500001, 750000))
            bim.append(f"{chrom} rs{chrom}_{j} 0 {pos} A G\n")
            p = rng.uniform(0.07, 0.93)
            calls = []
            for _ in range(4):
                dad, mom = [[int(rng.random() < p) for _ in range(2)] for _ in range(2)]
                calls.extend((sum(dad), sum(mom)))
                calls.extend(rng.choice(dad) + rng.choice(mom) for _ in range(2))
            calls.extend(int(rng.random() < p) + int(rng.random() < p) for _ in range(15))
            calls = [x if rng.random() > 0.045 else None for x in calls]
            calls.extend((calls[16], 0, 1))
            if empty:
                calls.append(None)
            if j == 0:
                calls[:34] = [0] * 34
            elif j == 1:
                calls[:34] = [1] + [0] * 33
            elif j == 2:
                calls[:34] = [None, 1, 0, 1] + [None] * 30
            elif j == 3:
                calls[:34] = [None, None, 0, 1] + [None] * 30
            founders = [x for x, s in zip(calls, samples) if s[2] == "0" and x is not None]
            eligible += len(founders) >= 2 and 0 < sum(founders) < 2 * len(founders)
            missing += calls.count(None)
            for k in range(0, len(calls), 4):
                bed.append(sum({0: 0, None: 1, 1: 2, 2: 3}[x] << (2 * t)
                               for t, x in enumerate(calls[k:k+4])))
    (root / "data.bed").write_bytes(bed)
    (root / "data.bim").write_bytes("".join(bim).encode())
    return [s[:2] for s in samples], chosen, {
        "samples": len(samples), "variants": len(bim), "nuclear_families": 4,
        "missing_genotypes": missing, "default_expectation_loci": eligible,
        "sha256": {p.name: sha(p) for p in sorted(root.glob("data.*")) + [root / "keep.txt"]},
    }


def run(cmd, root):
    result = subprocess.run([str(s) for s in cmd], cwd=root, capture_output=True,
                            text=True, errors="replace", timeout=180)
    if result.returncode:
        raise RuntimeError(f"{Path(cmd[0]).name} exited {result.returncode}\n"
                           f"{result.stdout[-1000:]}\n{result.stderr[-1000:]}")
    return result.stdout.strip()


def read_original(plink, root, name, opts):
    cmd = [plink, "--bfile", "data", "--genome", "full"]
    if opts.get("mode", "bounded") != "bounded":
        cmd.append(opts["mode"])
    if opts.get("nonfounders") == "yes":
        cmd.append("--nonfounders")
    for key in ("min", "max", "keep"):
        if key in opts:
            cmd.extend(("--" + key, opts[key]))
    if "ppc-gap" in opts:
        cmd.extend(("--ppc-gap", int(opts["ppc-gap"]) // 1000))
    run(cmd + ["--out", name, "--threads", "1", "--memory", "64"], root)
    with (root / (name + ".genome")).open(encoding="ascii") as stream:
        rows = [line.split() for line in stream if line.strip()]
    require(set(IDS + FLOATS + COUNTS) <= set(rows[0]), f"{name}: incomplete PLINK header")
    return [dict(zip(rows[0], values, strict=True)) for values in rows[1:]]


def identity(row):
    return tuple(row[k] for k in IDS)


def expected_flags(plink, root, name, opts, rows):
    if "cutoff" not in opts:
        return {}
    # Use PLINK's own full precision inclusive filters before .genome rounding.
    # PI > x is the complement of PI <= x, whereas PI >= x uses --min.
    higher = opts["boundary"] == "ge"
    threshold = dict(opts)
    threshold["min" if higher else "max"] = opts["cutoff"]
    test = read_original(plink, root, name + "_threshold", threshold)
    selected = set(map(identity, test))
    return {identity(r): "yes" if (identity(r) in selected) == higher else "no" for r in rows}


def read_native(java, jar, root, name, opts):
    dest = root / ("java_" + name)
    cmd = [java, "-jar", jar, "plink-tools", "--task", "genome",
           "--bfile", "data", "--out", dest.name, "--no-config", "--no-log"]
    for key, value in opts.items():
        cmd.extend(("--" + key, value))
    run(cmd, root)
    with (dest / "pairs.tsv").open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        require(reader.fieldnames and FIELDS <= set(reader.fieldnames),
                f"{name}: incomplete native header {reader.fieldnames}")
        return list(reader)


def compare(name, opts, ref, actual, ids, flags):
    expected_order = [a + b for a, b in itertools.combinations(ids, 2)]
    if "min" in opts or "max" in opts:
        retained = set(map(identity, ref))
        expected_order = [k for k in expected_order if k in retained]
    require(ref and list(map(identity, ref)) == expected_order, f"{name}: PLINK pair roster")
    require(len(ref) == len(actual), f"{name}: expected {len(ref)} pairs, got {len(actual)}")
    errors = dict.fromkeys(FLOATS, 0.0)
    numbers = missing = negatives = unresolved = flagged = 0
    for expected, row in zip(ref, actual, strict=True):
        pair = identity(expected)
        label = f"{name} {pair}"
        require(identity(row) == pair, f"{label}: wrong ID/order, found {identity(row)}")
        n = sum(int(expected[f"IBS{i}"]) for i in range(3))
        require(int(row["N"]) == n, f"{label}: expected {n} shared calls")
        status = "OK" if n else "UNRESOLVED"
        require(row["STATUS"] == status, f"{label}: expected {status}, got {row['STATUS']}")
        unresolved += n == 0
        for key in COUNTS:
            require(float(row[key]) == float(expected[key]),
                    f"{label} {key}: expected {expected[key]}, got {row[key]}")
        for key in FLOATS:
            if expected[key].lower() in ("na", "nan"):
                require(row[key] == "NA", f"{label} {key}: expected NA, got {row[key]}")
                missing += 1
                continue
            delta = abs(float(expected[key]) - float(row[key]))
            # Half a unit in the last displayed decimal, plus roundoff.
            tolerance = (5e-7 if key == "DST" else 5e-5) + 1e-12
            require(delta <= tolerance,
                    f"{label} {key}: expected {expected[key]}, got {row[key]}")
            errors[key] = max(errors[key], delta)
            numbers += 1
        negatives += float(expected["PI_HAT"]) < 0
        expected_flag = flags.get(pair, "NA")
        require(row["FLAG"] == expected_flag,
                f"{label} FLAG: expected {expected_flag}, got {row['FLAG']}")
        flagged += row["FLAG"] == "yes"
    return {
        "options": opts, "pairs": len(ref), "unresolved": unresolved,
        "flags_yes": flagged, "flags_checked": len(flags),
        "counts_checked": (len(COUNTS) + 1) * len(ref),
        "numbers_checked": numbers, "missing_values_checked": missing,
        "negative_pi_hat": negatives, "maximum_absolute_error": errors,
    }


def validate(plink, java, jar, root):
    version = run([plink, "--version"], root).splitlines()[0]
    require("PLINK v1.9" in version, f"Expected PLINK 1.9, got {version}")
    cohorts = {}
    cases = {}
    baseline = {}
    for group in ("standard", "no_overlap"):
        folder = root / group
        folder.mkdir()
        ids, chosen, cohorts[group] = generate(folder, group == "no_overlap")
        for name, opts in CASES.items():
            if (group == "no_overlap") != (name == "no_overlap"):
                continue
            ref = read_original(plink, folder, name, opts)
            flags = expected_flags(plink, folder, name, opts, ref)
            actual = read_native(java, jar, folder, name, opts)
            result = compare(name, opts, ref, actual, chosen if "keep" in opts else ids, flags)
            result["original_sha256"] = sha(folder / (name + ".genome"))
            if name == "default":
                baseline = {identity(r): r for r in ref}
                require(result["missing_values_checked"] > 0, "Expected unavailable PPC or ratio")
            elif name in ("nudge", "window", "families"):
                key = {"nudge": "Z2", "window": "HETHET", "families": "PI_HAT"}[name]
                changes = sum(r[key] != baseline[identity(r)][key] for r in ref)
                require(changes, f"{name}: no observed change to {key}")
                result["changed_" + key] = changes
            cases[name] = result
            print(f"{name}: {len(ref)} pairs matched", flush=True)
    require(cases["unbounded"]["negative_pi_hat"] > 0, "No negative estimates checked")
    require(cases["strict"]["flags_yes"] == 0 and cases["inclusive"]["flags_yes"] == 1,
            "Expected a single duplicate exactly at PI_HAT=1")
    require(cases["no_overlap"]["unresolved"] == cohorts["standard"]["samples"],
            "Missing specimen must contribute unresolved pairs")
    totals = {k: sum(r[k] for r in cases.values()) for k in (
        "pairs", "unresolved", "flags_yes", "flags_checked", "counts_checked",
        "numbers_checked", "missing_values_checked", "negative_pi_hat")}
    return {
        "synthetic": True, "seed": SEED, "cohorts": cohorts, "cases": cases,
        "total_pairs": totals["pairs"], "totals": totals, "version": version,
        "jar_sha256": sha(jar), "original_sha256": sha(plink),
        "verifier_sha256": sha(Path(__file__)),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True, type=Path, help="Java executable")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--home", required=True, type=Path, help="Contains plink1/plink.exe")
    parser.add_argument("--report", required=True, type=Path, help="New JSON file")
    args = parser.parse_args()
    plink = args.home.resolve() / "plink1" / "plink.exe"
    java, jar = args.java.resolve(), args.jar.resolve()
    for path in (plink, java, jar):
        if not path.is_file():
            print(f"SKIP3. Missing {path}. Supply a local executable or JAR and retry.", file=sys.stderr)
            return 3
    if args.report.exists():
        parser.error("Choose a new --report path")
    try:
        with tempfile.TemporaryDirectory(prefix="plink-genome-", dir=Path.cwd()) as scratch:
            report = validate(plink, java, jar, Path(scratch))
        with args.report.open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(report, stream, sort_keys=True, indent=2, allow_nan=False)
            stream.write("\n")
    except (OSError, ValueError, RuntimeError, subprocess.TimeoutExpired) as error:
        print(f"FAIL2. {error}. Check PLINK, the Java build and the report path.", file=sys.stderr)
        return 2
    print(f"Verified {report['total_pairs']} pairs across {len(CASES)} profiles.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
