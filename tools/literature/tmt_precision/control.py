# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent P144 rounding and permutation control on the deposited protein table.

All triples are lower bound, nominal value, upper bound. The measurement bounds
are sensitivity assumptions. No plotted effects, log P values or assignments
from the workbook participate in this calculation.
"""
from bisect import bisect_right
from collections import Counter
import csv
from decimal import Decimal
from hashlib import sha256
from io import StringIO
from itertools import combinations
from math import fsum, hypot, log2, sqrt
from pathlib import Path
from statistics import median

PROTEIN_GROUPS = "2c9b68dcba7a69c493a56b6192b3b15e97adb34a07a67f2899cb638b46d8af18"
CHANNELS = (3, 5, 7, 2, 4, 6)
OBSERVED = ((0, 1, 2), (3, 4, 5))


def _logs(value, digits):
    # Decimal exponent is taken from the original text, including at powers of ten.
    half = Decimal(5).scaleb(value.adjusted() - digits)
    return (log2(value - half), log2(value), log2(value + half))


def _panel(refs, digits):
    raw = (refs / "proteinGroups.txt").read_bytes()
    if len(raw) != 12137912 or sha256(raw).hexdigest() != PROTEIN_GROUPS:
        raise ValueError("Restore the unchanged PXD057390 proteinGroups.txt")
    table = csv.DictReader(StringIO(raw.decode("utf8"), newline=""),
                           delimiter="\t", quoting=csv.QUOTE_NONE)
    seen, selected = set(), {}
    eligible = 0
    for row in table:
        key = int(row["id"])
        if key in seen:
            raise ValueError(f"Duplicate protein group {key}")
        seen.add(key)
        if int(row["Unique peptides"]) < 1 or any(row[field] for field in
                ("Only identified by site", "Potential contaminant", "Reverse")):
            continue
        eligible += 1
        signals = [Decimal(row[f"Reporter intensity corrected {i}"]) for i in range(1, 11)]
        if min(signals) > 0:
            selected[key] = [_logs(signals[i-1], digits) for i in CHANNELS]
    if (len(seen), eligible, len(selected)) != (9280, 8815, 8558):
        raise ValueError("Unexpected P144 panel membership")

    # Separate order statistics permit the two central measurements to change rank.
    medians = [tuple(median(column) for column in zip(*channel))
               for channel in zip(*selected.values())]
    centered = {key: [(lo - top, x - mid, hi - bottom)
                      for (lo, x, hi), (bottom, mid, top) in zip(row, medians)]
                for key, row in selected.items()}
    return medians, centered, dict(export_rows=len(seen), eligible=eligible, complete=len(centered))


def _difference(a, b):
    return a[0] - b[2], a[1] - b[1], a[2] - b[0]


def _absolute(bounds):
    low, point, high = bounds
    return max(0., low, -high), abs(point), max(abs(low), abs(high))


def _tail(t):
    # Exact two-sided Student tail at four degrees of freedom, t >= 0.
    h = hypot(t, 2.)
    return min(1., (4./h/(h+t))**2 * (1. + .5*t/h))


def _test(row, groups):
    means = [tuple(fsum(column) / 3 for column in zip(*(row[i] for i in group)))
             for group in groups]
    effect = _difference(*means)
    pairs = [_absolute(_difference(row[i], row[j]))
             for group in groups for i, j in combinations(group, 2)]
    se = tuple(sqrt(fsum(x*x for x in column)/18) for column in zip(*pairs))
    lo, point, hi = _absolute(effect)
    p = _tail(point / se[1]) if se[1] else 1.
    if not se[0]:
        return effect, se, (0., p, 1.)
    return effect, se, (_tail(hi / se[0]), p, _tail(lo / se[2]))


def _allocations(draws):
    if not draws:
        raise ValueError("Supply at least one six-channel permutation")
    counts = Counter()
    for draw in draws:
        if sorted(draw) != list(range(6)):
            raise ValueError("Each draw must permute indices 0 through 5")
        # Reversing the groups changes the effect sign but preserves the two-sided P.
        a, b = sorted(draw[:3]), sorted(draw[3:])
        counts[(tuple(a), tuple(b)) if a < b else (tuple(b), tuple(a))] += 1
    return counts


def control(refs: Path, draws: list[tuple[int, ...]], digits=5) -> dict:
    """Return six channel medians, per-group bounds and decision counts for P144."""
    if type(digits) is not int or not 1 <= digits <= 16:
        raise ValueError("Use 1 to 16 significant digits")
    allocations = _allocations(draws)
    medians, centered, audit = _panel(refs, digits)
    rows = {}
    for key, x in centered.items():
        effect, se, p = _test(x, OBSERVED)
        rows[key] = dict(effect=effect, se=se, p=p)

    # Use weighted empirical distributions, keeping all ties at a threshold.
    obs = [sorted(column) for column in zip(*(row["p"] for row in rows.values()))]
    null = []
    for groups, multiplicity in allocations.items():
        tails = (_test(x, groups)[2] for x in centered.values())
        null.append((multiplicity, [sorted(column) for column in zip(*tails)]))

    def fdr(column, threshold, size):
        hits = sum(n * bisect_right(samples[column], threshold) for n, samples in null)
        return min(1., hits / (len(draws) * size))

    for row in rows.values():
        lo, point, hi = row["p"]
        # This row counts at its own threshold even when its upper endpoint
        # exceeds its lower endpoint, in which case it is absent from that rank.
        certain = bisect_right(obs[2], lo) + int(hi > lo)
        row["q"] = (fdr(2, lo, bisect_right(obs[0], hi)),
                    fdr(1, point, bisect_right(obs[1], point)),
                    fdr(0, hi, max(1, certain)))

    def cutoff(p_index, q_index):
        return max((r["p"][p_index] for r in rows.values() if r["q"][q_index] <= .05),
                   default=-1.)

    guaranteed, nominal, possible = cutoff(0, 2), cutoff(1, 1), cutoff(2, 0)
    for key, row in rows.items():
        lo, p, hi = row["p"]
        row["selected"] = p <= nominal
        if hi <= guaranteed or row["q"][2] <= .05:
            row["status"] = "STABLE_PASS"
        elif lo > possible:
            row["status"] = "STABLE_FAIL"
        else:
            row["status"] = "UNRESOLVED"
        for field in ("effect", "se", "p", "q"):
            a, b, c = row[field]
            if not a <= b <= c:
                raise ArithmeticError(f"Invalid {field} bounds for group {key}")
        if ((row["status"] == "STABLE_PASS" and not row["selected"]) or
                (row["status"] == "STABLE_FAIL" and row["selected"])):
            raise ArithmeticError(f"Stability contradicts the nominal decision for group {key}")
    counts = Counter(row["status"] for row in rows.values())
    audit.update(draws=len(draws), allocations=len(allocations),
                 selected=sum(r["selected"] for r in rows.values()),
                 stable_pass=counts["STABLE_PASS"], stable_fail=counts["STABLE_FAIL"],
                 unresolved=counts["UNRESOLVED"])
    return dict(medians=medians, rows=rows, audit=audit)
