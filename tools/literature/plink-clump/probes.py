#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare standard .clumped reports on synthetic diploid autosomal panels.

Usage: python probes.py JAVA JAR PLINK NEWDIR

Each case gets a new working directory with the same BED and association
inputs for both programs. No external data, Python packages or downloads.
The source behavior checked here is PLINK 1.9 plink_ld.c, clump_reports().
Each direct reference run also checks the reference report retained by Java.
Accounted differences are collected across cases and cause a nonzero exit.
"""

import argparse
import csv
import hashlib
import json
import math
import random
import shutil
import subprocess
from dataclasses import dataclass
from decimal import Decimal
from itertools import zip_longest
from pathlib import Path


FIELDS = "CHR F SNP BP P TOTAL NSIG S05 S01 S001 S0001 SP2".split()
DIFF_FIELDS = ["ROW", "FIELD", "PLINK", "JAVA"]


@dataclass
class Panel:
    seed: int
    founders: int
    offspring: int
    # Chromosome, position, ID and allele-2 counts in FAM order. -1 is missing.
    markers: list[tuple[int, int, str, list[int]]]
    reports: list[list[tuple[str, str]]]


@dataclass
class Case:
    name: str
    panel: Panel
    p1: float
    p2: float
    r2: float
    kb: int
    overlap: bool = False
    first: bool = False


def boundaries() -> Panel:
    seed = 17023
    rng = random.Random(seed)
    founders, offspring = 47, 24
    # The first parents are both heterozygous, so their children's genotypes
    # can vary independently at linked markers. Including them would change LD.
    base = [1, 1] + [0, 2, 0, 1, 2] * 9
    markers, report = [], []
    center = 1_000_005
    for offset, name, p in [
        (-250000, "outsideL", "0.009872"),
        (-249999, "insideL", "0.009998"),
        (-3000, "nsig", "0.05"),
        (-2000, "s05", "0.01"),
        (-1000, "s01", "0.001"),
        (-999, "s001", "0.0001"),
        (-2, "s0001", "0.00009983"),
        (-1, "partial", "0.000003147"),
        (0, "leadZ", "0"),
        (0, "leadA", "0"),
        (1, "duplicate", "0.003417"),
        (2, "mono", "0.00006731"),
        (3, "uncalled", "0.00008322"),
        (4, "unreported", None),
        (249999, "insideR", "0.00004964"),
        (250000, "outsideR", "0.01"),
    ]:
        calls = [2 - x for x in base] if offset < 0 else base.copy()
        calls += [rng.randrange(2) + rng.randrange(2) for _ in range(offspring)]
        if name == "partial":
            for i in range(2, founders, 4):
                calls[i] = -1
        elif name in ("mono", "uncalled"):
            calls = [0 if name == "mono" else -1] * len(calls)
        markers.append((1, center + offset, name, calls))
        if p is not None:
            report.append((name, p))
    for name, p in [("chr2", "3.21987e-7"), ("unity", "1")]:
        markers.append((2, center + int(name == "unity"), name, base + [1] * offspring))
        report.append((name, p))
    # Count additional associations at both the index and a proxy. The two
    # absent top rows must never become indices or contribute to a histogram.
    report += [("leadZ", "0.0023"), ("duplicate", "0.00023"),
               ("duplicate", "0.01"), ("duplicate", "0.36"),
               ("absent", "1e-12"), ("absent", "1e-9")]
    return Panel(seed, founders, offspring, markers, [report[::-1]])


def overlapping() -> Panel:
    seed = 29731
    rng = random.Random(seed)
    founders = 96
    calls = [rng.randrange(2) + rng.randrange(2) for _ in range(founders)]
    # The flanks cannot reach one another at 100 kb, but each can reach bridge.
    markers = [(1, bp, name, calls) for bp, name in [
        (100000, "left"), (175000, "bridge"), (250000, "right"),
        (250100, "rightProxy"), (800000, "onlySecond")]]
    # Haplotype counts in the ratio 3:1:1:3 with no phase ambiguity give
    # exactly r^2 = 0.25. The last two cases lower the cutoff just below it.
    markers += [(3, 101, "exact", [0, 0, 0, 0, 2, 2, 2, 2] * 12),
                (3, 102, "quarter", [0, 0, 0, 2, 0, 2, 2, 2] * 12)]
    first = [("right", "1.234e-7"), ("bridge", "0.003"),
             ("left", "3.128e-10"), ("quarter", "2.678e-6"),
             ("exact", "1e-8")]
    second = [("onlySecond", "1.427e-11"), ("rightProxy", "0.004"),
              ("left", "1.243e-10"), ("right", "1.234e-7"),
              ("bridge", "0.002"), ("exact", "0.03")]
    return Panel(seed, founders, 0, markers, [first, second])


def linked(seed: int, founders: int, two_files: bool) -> Panel:
    """Simulate linked chromosomes, then discard phase before writing calls."""
    rng = random.Random(seed)
    markers, report, other = [], [], []

    def probability() -> str:
        # Four significant digits, avoiding exact half-rounding ambiguities.
        m = 10 * rng.randrange(100, 1000) + rng.choice((1, 2, 3, 4, 6, 7, 8, 9))
        return f"{m}e-{rng.randrange(4, 14)}"

    for chrom in (1, 2, 22):
        bp = 1_000_000
        for j in range(80):
            if j % 10 == 0:
                freq = rng.uniform(0.15, 0.46)
                template = [int(rng.random() < freq) for _ in range(2 * founders)]
            noise = rng.choice((0, 0.01, 0.05, 0.15, 0.35))
            phase = [x ^ int(rng.random() < noise) for x in template]
            miss = rng.choice((0, 0.02, 0.11))
            calls = [-1 if rng.random() < miss else phase[k] + phase[k + 1]
                     for k in range(0, len(phase), 2)]
            if j % 3 == 1:
                calls = [2 - x if x >= 0 else -1 for x in calls]
            bp += rng.randint(50, 55000)
            name = f"v{chrom}_{j:03}"
            markers.append((chrom, bp, name, calls))
            if j % 13:
                report.append((name, probability()))
            if two_files and j % 3:
                other.append((name, probability()))
    rng.shuffle(report)
    rng.shuffle(other)
    return Panel(seed, founders, 0, markers, [report, other] if two_files else [report])


def cases() -> list[Case]:
    edge = boundaries()
    shared = overlapping()
    small = linked(21841, 67, False)
    large = linked(91163, 137, True)
    return [
        Case("boundaries", edge, 0.01, 0.01, 0.99, 250),
        Case("standard", edge, 1e-4, 0.01, 0.5, 250),
        Case("all_indices", edge, 1, 1, 0.001, 1),
        Case("two_files", shared, 1e-4, 0.01, 0.25, 100),
        Case("overlap", shared, 1e-4, 0.01, 0.25, 100, True),
        Case("first", shared, 1e-4, 0.01, 0.2499, 100, False, True),
        Case("first_overlap", shared, 1e-4, 0.01, 0.2499, 100, True, True),
        Case("linked", small, 5e-8, 1e-4, 0.1, 500),
        Case("linked_overlap", large, 0.01, 0.01, 0.01, 1000, True),
        Case("linked_first", large, 1e-5, 0.05, 0.5, 250, False, True),
    ]


def write_inputs(work: Path, panel: Panel) -> list[str]:
    n = panel.founders + panel.offspring
    with (work / "ref.fam").open("x", encoding="ascii", newline="\n") as fam:
        for j in range(n):
            parents = "0 0" if j < panel.founders else "p0 p1"
            fam.write(f"family p{j} {parents} {1 + j % 2} -9\n")
    with (work / "ref.bim").open("x", encoding="ascii", newline="\n") as bim, \
            (work / "ref.bed").open("xb") as bed:
        bed.write(b"\x6c\x1b\x01")
        for chrom, bp, name, genotypes in panel.markers:
            if len(genotypes) != n:
                raise ValueError(f"Wrong number of genotypes for {name}")
            bim.write(f"{chrom}\t{name}\t0\t{bp}\tA\tG\n")
            row = bytearray((n + 3) // 4)
            for j, dosage in enumerate(genotypes):
                row[j // 4] |= {-1: 1, 0: 0, 1: 2, 2: 3}[dosage] << (2 * (j % 4))
            bed.write(row)
    names = []
    for i, rows in enumerate(panel.reports, 1):
        names.append(f"assoc{i}.tsv")
        with (work / names[-1]).open("x", encoding="ascii", newline="\n") as f:
            f.write("SNP\tP\n")
            for name, p in rows:
                f.write(f"{name}\t{p}\n")
    return names


def invoke(work: Path, cmd: list[str]) -> str:
    result = subprocess.run(cmd, cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            encoding="utf-8", errors="replace", timeout=180)
    if result.returncode:
        raise RuntimeError(f"{work.name}: {cmd[0]} exited {result.returncode}\n{result.stdout[-4000:]}")
    return result.stdout


def read_report(path: Path, *, upstream: bool) -> list[list[str]]:
    with path.open(encoding="utf-8") as f:
        rows = ([line.split() for line in f if line.strip()] if upstream
                else list(csv.reader(f, delimiter="\t")))
    if not rows or rows[0] != FIELDS or (upstream and len(rows) < 2):
        raise ValueError(f"{path}: bad header or no clumps: {rows[:1]}")
    for i, row in enumerate(rows[1:], 1):
        if len(row) != len(FIELDS):
            raise ValueError(f"{path}: malformed clump {i}: {row}")
    return rows[1:]


def require_same(path: Path, expected: list[list[str]], saved: list[list[str]]) -> None:
    for i, (a, b) in enumerate(zip_longest(expected, saved), 1):
        if a != b:
            raise ValueError(f"{path}: unexpected record {i}. Independent {a!r}, saved {b!r}")


def compare(case: Case, output: Path, expected: list[list[str]], actual: list[list[str]]) -> dict:
    upstream = output / "upstream.clumped"
    require_same(upstream, expected, read_report(upstream, upstream=True))
    # Each index P must also be the full-precision minimum for its reported
    # file and ID. Rounding alone could conceal a wrong duplicate selection.
    source = {}
    for i, rows in enumerate(case.panel.reports, 1):
        for name, p in rows:
            key = str(i), name
            source[key] = min(source.get(key, 1.0), float(p))
    differences = []
    for i, (ref, got) in enumerate(zip_longest(expected, actual), 1):
        if got is not None:
            p = float(got[4])
            if p != source.get((got[1], got[2])):
                raise ValueError(f"{case.name}: Java clump {i} has no matching original index P: {got}")
        if ref is None or got is None:
            differences.append([str(i), "ROW", "NA" if ref is None else ref[2],
                                "NA" if got is None else got[2]])
            continue
        for field, a, b in zip(FIELDS, ref, got):
            if field == "P":
                # Preserve the direct three-digit check independently of the
                # bridge's half-unit tolerance. The fixtures avoid half ties.
                rounded = Decimal(a) == Decimal(format(p, ".3g"))
                tolerance = 0 if p == 0 else 0.500001 * 10 ** (math.floor(math.log10(p)) - 2)
                if rounded != (abs(float(a) - p) <= tolerance):
                    raise ValueError(f"{case.name}: rounding checks disagree at row {i}: {a} vs {b}")
                if rounded:
                    continue
            elif a == b:
                continue
            differences.append([str(i), field, a, b])
    path = output / "differences.tsv"
    with path.open(encoding="utf-8", newline="") as f:
        require_same(path, [DIFF_FIELDS, *differences], list(csv.reader(f, delimiter="\t", strict=True)))
    if differences and "differences.tsv" not in (output / "WARNINGS.md").read_text(encoding="utf-8"):
        raise ValueError(f"{case.name}: WARNINGS.md omits differences.tsv despite discrepancies")
    return {
        "status": "DIFFERENCES" if differences else "PASS",
        "differences": [dict(zip(DIFF_FIELDS, row)) for row in differences],
        "upstream_clumps": len(expected),
        "case": case.name, "seed": case.panel.seed, "founders": case.panel.founders,
        "offspring": case.panel.offspring, "markers": len(case.panel.markers),
        "input_rows": [len(t) for t in case.panel.reports],
        "p1": case.p1, "p2": case.p2, "r2": case.r2, "kb": case.kb,
        "allow_overlap": case.overlap, "index_first": case.first,
        "clumps": len(actual), "secondary_rows": sum(int(row[5]) for row in actual),
        "sp2_rows": sum(len(row[-1].split(",")) for row in actual if row[-1] != "NONE"),
    }


def probe(case: Case, root: Path, java: str, jar: Path, plink: str) -> dict:
    work = root / case.name
    work.mkdir()
    files = write_inputs(work, case.panel)
    reference = [plink, "--bfile", "ref", "--clump", *files, "--out", "original",
                 "--memory", "128", "--threads", "1"]
    project = [java, "-jar", str(jar), "plink-clump", "--bfile", "ref",
               "--input", ",".join(files), "--allow-overlap", str(case.overlap).lower(),
               "--index-first", str(case.first).lower(), "--compare-plink", plink,
               "--out", "native", "--no-config", "--no-log"]
    for flag in ("p1", "p2", "r2", "kb"):
        value = str(getattr(case, flag))
        reference.extend(["--clump-" + flag, value])
        project.extend(["--" + flag, value])
    if case.overlap:
        reference.append("--clump-allow-overlap")
    if case.first:
        reference.append("--clump-index-first")
    # This 2020 Windows release can fail to open the first of several files.
    # Record the failed reference separately and verify that the requested Java
    # comparison also fails closed. No matching clumps can be credited for it.
    try:
        invoke(work, reference)
    except RuntimeError as exc:
        if (len(files) < 2 or "Failed to open" not in str(exc)
                or sha256(Path(plink)) != "cc18208102779ad856e430a9b48f18d04287dec871e2103ce584b7938952944e"):
            raise
        result = subprocess.run(project, cwd=work, capture_output=True, timeout=180)
        dest = work / "native"
        warning = (dest / "WARNINGS.md").read_text(encoding="utf-8")
        if (result.returncode != 2 or "FAIL2" not in warning or "Original PLINK failed" not in warning
                or list(dest.glob("*.tsv")) or (dest / "upstream.clumped").exists()):
            raise ValueError(f"{case.name}: comparison did not withhold results on source failure")
        print(f"ERROR {case.name} original PLINK failed to open multiple reports", flush=True)
        return {"case": case.name, "status": "REFERENCE_ERROR", "differences": [],
                "error": "PLINK failed to open a report on multi-file input", "files": len(files),
                "comparison_exit": result.returncode, "results_withheld": True}
    expected = read_report(work / "original.clumped", upstream=True)
    invoke(work, project)
    actual = read_report(work / "native" / "clumped.tsv", upstream=False)
    result = compare(case, work / "native", expected, actual)
    print(f"{result['status']} {case.name} ({len(actual)} clumps, "
          f"{len(result['differences'])} differences)", flush=True)
    return result


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def executable(name: str) -> str:
    found = shutil.which(name)
    if not found:
        raise FileNotFoundError(f"Supply an executable path for {name!r}")
    return str(Path(found).resolve(strict=True))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("java", metavar="JAVA")
    parser.add_argument("jar", metavar="JAR", type=Path)
    parser.add_argument("plink", metavar="PLINK")
    parser.add_argument("out", metavar="NEWDIR", type=Path)
    args = parser.parse_args()
    java, plink = executable(args.java), executable(args.plink)
    jar = args.jar.resolve(strict=True)
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    results = [probe(c, root, java, jar, plink) for c in cases()]
    differing = [row["case"] for row in results if row["differences"]]
    failed = [row["case"] for row in results if row["status"] == "REFERENCE_ERROR"]
    summary = {
        "status": "REFERENCE_ERROR" if failed else "DIFFERENCES" if differing else "PASS",
        "reference_failures": failed,
        "cases": len(results), "compared_fields": FIELDS, "differing_cases": differing,
        "difference_count": sum(len(row["differences"]) for row in results),
        "plink_sha256": sha256(Path(plink)), "jar_sha256": sha256(jar),
        "verifier_sha256": sha256(Path(__file__)), "results": results,
        **{name: sum(row[name] for row in results if row["status"] != "REFERENCE_ERROR")
           for name in ("clumps", "secondary_rows", "sp2_rows")},
    }
    with (root / "summary.json").open("x", encoding="utf-8", newline="\n") as f:
        json.dump(summary, f, sort_keys=True, indent=2)
        f.write("\n")
    if failed:
        raise SystemExit(f"ERROR in {', '.join(failed)}. Review all differences in {root / 'summary.json'}")
    if differing:
        raise SystemExit(f"DIFFERENCES in {', '.join(differing)}. See {root / 'summary.json'}")
    print(f"PASS {len(results)} cases, {summary['clumps']} ordered clumps", flush=True)


if __name__ == "__main__":
    main()
