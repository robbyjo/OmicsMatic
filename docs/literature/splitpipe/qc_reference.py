# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent, synthetic NumPy check of the P085 cells 11–14 QC replay."""
from collections import Counter
from pathlib import Path

import numpy as np


FIELDS = ("cell_barcode", "Batch", "total_counts", "pct_counts_mt", "doublet_scores")
FILTERS = ("member", "ge250", "mt_le10", "le50000", "batch5_ge500", "batch5_mt_le5")
STAGES = (
    "lt_p95_total_counts", "lt_p95_pct_counts_mt", "lt_p95_doublet_scores", "strict_pass",
    *(f"{route}_{step}" for route in ("source", "qualified") for step in FILTERS),
)


def _observations():
    # Deliberate ties, thresholds and alternate spellings. A passing barcode can
    # re-enter within the same batch, in another batch, or in a singleton batch.
    rows = [
        ("min", "Batch1", "250", "10", ".2"),
        ("max", "Batch1", "5e4", "0", ".1"),
        ("low", "Batch1", "249", "2", ".2"),
        ("high", "Batch1", "50001", "2", ".2"),
        ("mt", "Batch1", "250", "10.01", ".2"),
        ("shared", "Batch1", "700", "3", ".1"),
        ("within", "Batch1", "800", "3", ".1"),
        ("within", "Batch1", "900", "4", "1.0"),
        ("top", "Batch1", "90000", "80", ".7"),
        ("limit5", "Batch5", "500", "5", ".3"),
        ("low5", "Batch5", "499", "5", ".1"),
        ("mt5", "Batch5", "500", "5.01", ".1"),
        ("shared", "Batch5", "600", "2", "1"),
        ("top5", "Batch5", "60000", "12", ".8"),
        ("shared", "single", "200", "1", "0"),
        ("case", "batch5", "251", "9", "0.10"),
        ("other", "batch5", "300", "10", "0.15"),
    ]
    # For 21 observations the zero-based 95th percentile is rank 19.
    for i in range(21):
        x = min(i, 19)
        rows.append((f"tie{i}", "ties", str(300 + x), str(x / 4), str(x / 32)))

    rng = np.random.default_rng(85421)
    for batch, size in (("Batch2", 137), ("Batch3", 326), ("Batch4", 509)):
        for _ in range(size):
            rows.append((f"bc{rng.integers(400):04d}", batch, str(rng.integers(60000)),
                         str(rng.integers(1501) / 100), str(rng.integers(1001) / 1000)))
    rng.shuffle(rows)
    return rows


def _compare(path, expected, numeric=()):
    """Require exact row order, field count, labels, decision flags and integer counts."""
    actual = [tuple(line.split("\t")) for line in path.read_text(encoding="utf-8").splitlines()]
    if len(actual) != len(expected):
        raise AssertionError(f"{path.name} has {len(actual)} lines, expected {len(expected)}")
    for line, (got, want) in enumerate(zip(actual, expected), 1):
        if len(got) != len(want):
            raise AssertionError(f"{path.name} line {line} has {len(got)} fields, expected {len(want)}")
        for col, (a, b) in enumerate(zip(got, want)):
            location = f"{path.name} line {line} column {expected[0][col]}"
            if line > 1 and col in numeric:
                np.testing.assert_allclose(float(a), b, rtol=2e-15, atol=0, err_msg=location)
            elif a != b:
                raise AssertionError(f"{location} was {a!r}, expected {b!r}")


def verify_qc(run, root: Path) -> dict:
    """Run the CLI in an empty caller-owned directory and verify all four reports."""
    rows = _observations()
    tsv = root / "observations.tsv"
    dest = root / "qc"
    tsv.write_text("".join("\t".join(r) + "\n" for r in [FIELDS, *rows]), encoding="utf-8")
    run("qc", "--input", tsv, "--out", dest)

    barcodes = np.array([r[0] for r in rows])
    batch = np.array([r[1] for r in rows])
    values = np.array([r[2:] for r in rows], dtype=np.float64)
    groups = {label: batch == label for label in dict.fromkeys(r[1] for r in rows)}
    cutoffs = {label: np.quantile(values[mask], 0.95, axis=0) for label, mask in groups.items()}
    below = values < np.stack([cutoffs[label] for label in batch])
    strict = below.all(axis=1)
    source = np.isin(barcodes, barcodes[strict])
    qualified = np.zeros_like(strict)
    for mask in groups.values():
        qualified[mask] = np.isin(barcodes[mask], barcodes[mask & strict])

    counts, mt = values[:, :2].T
    other = batch != "Batch5"
    rules = (counts >= 250, mt <= 10, counts <= 50000, other | (counts >= 500), other | (mt <= 5))
    routes = [np.logical_and.accumulate(np.column_stack((member, *rules)), axis=1)
              for member in (source, qualified)]
    flags = np.column_stack((below, strict, *routes))
    different = (source != qualified) | (qualified != strict)

    batches = [("Batch", "input_rows", *(f"p95_{name}" for name in FIELDS[2:]), *STAGES)]
    for label, mask in groups.items():
        batches.append((label, str(mask.sum()), *cutoffs[label], *map(str, flags[mask].sum(axis=0))))
    _compare(dest / "qc-batches.tsv", batches, numeric=(2, 3, 4))

    header = ("input_row", *FIELDS, "barcode_occurrences", "batch_barcode_occurrences", *STAGES)
    barcode_counts = Counter(barcodes)
    pair_counts = Counter(zip(barcodes, batch))
    decisions = [header]
    differences = [header]
    kept = [FIELDS]
    for i, row in enumerate(rows):
        record = (str(i + 1), *row, str(barcode_counts[row[0]]), str(pair_counts[row[:2]]),
                  *("true" if flag else "false" for flag in flags[i]))
        decisions.append(record)
        if different[i]:
            differences.append(record)
        if routes[0][i, -1]:
            kept.append(row)
    _compare(dest / "qc-decisions.tsv", decisions)
    _compare(dest / "qc-differences.tsv", differences)
    _compare(dest / "qc-kept.tsv", kept)
    return {"rows": len(rows), "differences": int(different.sum()), "source_kept": len(kept) - 1,
            "qualified_kept": int(routes[1][:, -1].sum())}
