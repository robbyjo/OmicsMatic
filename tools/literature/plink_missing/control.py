# SPDX-License-Identifier: GPL-3.0-or-later
"""Deterministic PLINK controls. All participant labels and genotype calls are synthetic."""
from dataclasses import dataclass
from fractions import Fraction
from math import comb, log
import random


@dataclass(frozen=True)
class Run:
    key: str
    cases: int
    controls: int
    cutoff: str = ""
    tests: int = 1
    gap: str = ""
    mid: bool = False
    allow: bool = False
    zero: bool = False
    report: str = "1"
    mixed: bool = False


# P243 uses published post-QC totals to exercise the arithmetic only. Its
# testing-family sizes are unspecified. 100,000 is an illustrative choice.
RUNS = [
    Run("R022_GEL", 3618, 13667, "1e-5"),
    Run("R022_DDD_UKHLS", 6397, 9270, "1e-5"),
    Run("P243_I", 2006, 8350, ".1", 100000),
    Run("P243_II", 1090, 5067, ".1", 100000),
    Run("P243_III", 2315, 3230, ".1", 100000),
    Run("R048_rule", 500, 600, "1e-4"),
    Run("R039_gap", 100, 100, gap=".02"),
    Run("default", 49, 36, mixed=True),
    Run("mid", 49, 36, mid=True, mixed=True),
    Run("unknown", 49, 36, allow=True, mixed=True),
    Run("binary", 49, 36, zero=True, allow=True, mixed=True),
    Run("pfilter", 49, 36, ".05", mid=True, report=".01", mixed=True),
    Run("underflow", 1024, 1024, "1e-5"),
]


def exact(a, b, n, m, mid):
    """Enumerate conditional tables using integer weights, independent of Java."""
    count = a + b
    weight = comb(n, a) * comb(m, b)
    tail = 0
    for x in range(max(0, count-m), min(n, count)+1):
        other = comb(n, x) * comb(m, count-x)
        if other < weight:
            tail += 2 * other
        elif other == weight:
            tail += (1 if mid else 2) * other
    result = Fraction(tail, 2 * comb(n+m, count))
    return result, log(result.numerator) - log(result.denominator)


def panel(run, prefix):
    rng = random.Random(5172)
    people = []
    for group, n in [(1, run.cases), (0, run.controls)]:
        for i in range(n):
            sex = 0 if run.mixed and i % 11 == 4 else 1 + i % 2
            people.append((sex, group))
    if run.mixed:
        people.extend([(1, None), (2, None)])
    fam = []
    for i, (sex, group) in enumerate(people):
        outcome = -9 if group is None else group + int(not run.zero)
        parents = "S0 S1" if run.mixed and i in (2, 3) else "0 0"
        fam.append(f"F S{i} {parents} {sex} {outcome}\n")
    prefix.with_suffix(".fam").write_bytes("".join(fam).encode())
    variants = []
    bed = bytearray([0x6c, 0x1b, 1])
    bim = []

    def add(chrom, calls):
        k = len(variants) + 1
        snp = f"v{k}"
        bins = bytearray((len(calls) + 3) // 4)
        totals, missing = [0, 0], [0, 0]
        for j, ((sex, group), code) in enumerate(zip(people, calls, strict=True)):
            bins[j//4] |= code << (2 * (j % 4))
            if group is None or (not sex and not run.allow) or (chrom == 24 and sex != 1):
                continue
            totals[group] += 1
            missing[group] += int(code == 1 or (code == 2 and sex == 1 and chrom in (23, 24)))
        line = f"{chrom}\t{snp}\t0\t{k}\tA\tG\n"
        bim.append(line)
        bed.extend(bins)
        variants.append((chrom, snp, missing[1], missing[0], totals[1], totals[0], bins, line))

    add(1, [0] * len(people))
    add(1, [1] * len(people))
    if run.mixed:
        for chrom in [1, 23, 24, 25, 26]:
            for _ in range(18):
                add(chrom, rng.choices([0, 1, 2, 3], weights=[6, 2, 2, 5], k=len(people)))
    else:
        calls = rng.choices([0, 2, 3], k=len(people))
        # Include every case-only no-call count from one to 45, plus a
        # mirrored imbalance and nearly equal rates in the two groups.
        for a, b in [(i, 0) for i in range(1, 46)] + [(0, 18), (7, 12), (8, 8), (6, 4), (7, 4)]:
            x = calls.copy()
            x[:a] = [1] * a
            x[run.cases:run.cases+b] = [1] * b
            add(1, x)
        if run.key == "underflow":
            add(1, [1] * run.cases + [0] * run.controls)
    prefix.with_suffix(".bed").write_bytes(bed)
    prefix.with_suffix(".bim").write_bytes("".join(bim).encode())
    return variants
