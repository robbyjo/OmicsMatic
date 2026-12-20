# SPDX-License-Identifier: GPL-3.0-or-later
"""Check every Java cell call against sparse-call decisions recomputed from a Tapestri H5.

Read /all_barcodes, independently compare /assays, and report disagreements.
The stored calls and the assay membership never determine a reconstructed call.
"""
import csv
import hashlib
import math

import h5py
import numpy as np


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _hash(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def _compare(first, second):
    return dict(reference=int(second.sum()), shared=int((first & second).sum()),
                calculated_only=int((first & ~second).sum()), reference_only=int((second & ~first).sum()),
                disagreements=int((first != second).sum()))


def _assay(h5, raw, barcodes, ids):
    """Map the assay rows explicitly. Do not silently strip suffixes or merge labels."""
    path = "assays/dna_read_counts"
    if path not in h5:
        return None, {"status": "assay_absent"}
    assay = h5[path]
    names = list(assay["ra/barcode"].asstr()[:])
    other_ids = list(assay["ca/id"].asstr()[:])
    other = assay["layers/read_counts"]
    _require(other.shape == (len(names), len(other_ids)), "Assay dimensions")
    _require(len(set(names)) == len(names) and len(set(other_ids)) == len(other_ids),
             "Duplicate barcode or amplicon in assay")
    # This diagnostic reports the literal overlap first. A second comparison permits
    # only the observed raw '<id>-1' to called '<id>' convention, and only if unique.
    targets = {name: i for i, name in enumerate(names)}
    source = np.full(len(names), -1, dtype=np.int64)
    exact = suffixed = 0
    for i, value in enumerate(barcodes):
        literal = targets.get(value)
        alternate = targets.get(value[:-2]) if value.endswith("-1") else None
        _require(literal is None or alternate is None, "Ambiguous exact and terminal -1 matches")
        if literal is None and alternate is None:
            continue
        j = literal if literal is not None else alternate
        _require(source[j] == -1, "Two raw identifiers match one assay barcode")
        source[j] = i
        if literal is not None:
            exact += 1
        else:
            suffixed += 1
    matched = source >= 0
    aligned = source[matched]
    flags = np.zeros(len(barcodes), dtype=bool)
    flags[aligned] = True
    info = dict(status="compared", rows=len(names), exact_ids=exact, raw_suffix_minus_one=suffixed,
                unmatched_assay_ids=int((~matched).sum()), order_agrees=bool(np.all(np.diff(aligned) > 0)),
                same_amplicon_order=ids == other_ids, raw_only_amplicons=len(set(ids) - set(other_ids)),
                assay_only_amplicons=len(set(other_ids) - set(ids)))
    if info["raw_only_amplicons"] or info["assay_only_amplicons"]:
        info["status"] = "different_amplicon_sets"
        return flags, info
    positions = {a: i for i, a in enumerate(other_ids)}
    columns = [positions[a] for a in ids]
    # Avoid point reads scattered across compressed chunks. Compare contiguous raw blocks
    # to the much smaller called cohort, using the name-based row and column index.
    order = np.argsort(aligned)
    locations, rows = aligned[order], np.flatnonzero(matched)[order]
    mismatched_rows = mismatched_values = compared = 0
    for start in range(0, len(locations), 1024):
        positions = locations[start:start + 1024]
        indices = rows[start:start + 1024]
        sorted_rows = np.argsort(indices)
        expected = other[indices[sorted_rows], :][np.argsort(sorted_rows)][:, columns]
        # Group by raw chunk to bound memory even for widely separated matches.
        blocks = positions // 4096
        for block in np.unique(blocks):
            mask = blocks == block
            lo = int(block) * 4096
            x = raw[lo:lo + 4096][positions[mask] - lo]
            different = x != expected[mask]
            compared += len(x)
            mismatched_rows += int(different.any(axis=1).sum())
            mismatched_values += int(different.sum())
    _require(compared == len(aligned), "Incomplete assay vector comparison")
    info.update(compared_vectors=compared, different_vectors=mismatched_rows, different_values=mismatched_values)
    return flags, info


def _calculate(h5):
    group = h5["all_barcodes/dna_read_counts"]
    matrix = group["layers/read_counts"]
    rows, width = matrix.shape
    _require(rows and width and matrix.dtype.kind in "iu", "Expected an integer count matrix")
    barcodes = group["ra/barcode"].asstr()[:]
    ids = list(group["ca/id"].asstr()[:])
    _require(barcodes.shape == (rows,) and len(ids) == width and len(set(ids)) == width,
             "Inconsistent raw row or column identifiers")
    _require(len(set(barcodes)) == rows, "Duplicate raw barcode")
    stored = None
    if "ra/cellfinder_pass" in group:
        flags = group["ra/cellfinder_pass"][:]
        _require(flags.shape == (rows,) and np.isin(flags, [0, 1]).all(), "Invalid cellfinder_pass")
        stored = flags.astype(bool)
    totals = np.empty(rows, dtype=np.int64)
    col = np.zeros(width, dtype=np.int64)
    # First pass uses integer reductions. Bound all sums before using fixed-width arithmetic.
    for start in range(0, rows, 8192):
        block = matrix[start:start + 8192]
        _require(block.min() >= 0 and int(block.max()) * rows * width <= np.iinfo(np.int64).max,
                 "Negative count or unsafe integer sum")
        sums = block.sum(axis=1, dtype=np.int64)
        totals[start:start + len(block)] = sums
        col += block[sums > 8 * width].sum(axis=0, dtype=np.int64)
    candidate = totals > 8 * width
    n = int(candidate.sum())
    _require(n > 0, "No candidate barcodes")
    reads = int(col.sum())
    _require(reads == int(totals[candidate].sum()), "Candidate read accounting")
    # A count is strictly above the panel threshold iff it exceeds the integer floor
    # of the exact rational cutoff. The same cancellation applies to column totals.
    threshold = reads / (5 * n * width)
    working = col > reads // (5 * width)
    count = int(working.sum())
    _require(count > 0, "No working amplicons")
    covered = np.zeros(rows, dtype=np.int64)
    positive = np.zeros_like(covered)
    for start in range(0, rows, 8192):
        relevant = np.flatnonzero(candidate[start:start + 8192])
        if not len(relevant):
            continue
        values = matrix[start:start + 8192][relevant][:, working]
        covered[start + relevant] = (values > reads // (5 * n * width)).sum(axis=1)
        positive[start + relevant] = (values > 0).sum(axis=1)
    calls = candidate & (5 * covered >= 4 * count)
    sensitivity = candidate & (5 * positive >= 4 * count)
    membership, assay = _assay(h5, matrix, barcodes, ids)
    comparisons = {"threshold_vs_positive": _compare(calls, sensitivity)}
    for name, labels in (("stored", stored), ("mapped_assay", membership)):
        if labels is not None:
            comparisons["threshold_vs_" + name] = _compare(calls, labels)
            comparisons["positive_vs_" + name] = _compare(sensitivity, labels)
    if stored is not None and membership is not None:
        comparisons["stored_vs_mapped_assay"] = _compare(stored, membership)
    counts = dict(barcodes=rows, amplicons=width, reads=int(totals.sum()), candidates=n,
                  candidate_reads=reads, threshold=threshold, working=count, cells=int(calls.sum()),
                  positive_cells=int(sensitivity.sum()), stored_cells=None if stored is None else int(stored.sum()),
                  working_fraction=count / width)
    data = dict(counts=counts, discrepancies=comparisons, assay=assay)
    if "assays/dna_read_counts/metadata/avg_panel_uniformity" in h5:
        reported = float(h5["assays/dna_read_counts/metadata/avg_panel_uniformity"][()].item())
        _require(math.isfinite(reported), "Invalid stored panel uniformity")
        data["reported_panel_uniformity"] = reported
        data["working_fraction_minus_reported"] = count / width - reported
    return data, (barcodes, totals, candidate, covered, calls, stored, sensitivity), (ids, col, working)


def check(path, root):
    """Require exact Java output agreement. Stored call discrepancies are separate observations."""
    with h5py.File(path, "r") as h5:
        report, expected, panels = _calculate(h5)
    barcodes, totals, candidate, covered, calls, stored, sensitivity = expected
    ids, col, working = panels
    n = report["counts"]["candidates"]
    boolean = ("false", "true")
    with (root / "barcodes.tsv").open(encoding="utf8", newline="") as f:
        rows = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        _require(next(rows, None) == ["barcode", "reads", "candidate", "covered", "cell", "stored", "positive_cell"],
                 "Wrong barcode header")
        for i, name in enumerate(barcodes):
            target = [name, str(totals[i]), boolean[int(candidate[i])], str(covered[i]) if candidate[i] else "",
                      boolean[int(calls[i])], str(int(stored[i])) if stored is not None else "",
                      boolean[int(sensitivity[i])]]
            _require(next(rows, None) == target, f"Barcode output mismatch at row {i + 1}")
        _require(next(rows, None) is None, "Extra barcode output rows")
    with (root / "amplicons.tsv").open(encoding="utf8", newline="") as f:
        rows = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        _require(next(rows, None) == ["amplicon", "reads", "mean", "working"], "Wrong amplicon header")
        for i, name in enumerate(ids):
            r = next(rows, [])
            _require(len(r) == 4 and r[0] == name and r[1] == str(col[i])
                     and math.isclose(float(r[2]), int(col[i]) / n, rel_tol=1e-12, abs_tol=1e-12)
                     and r[3] == boolean[int(working[i])], f"Amplicon output mismatch at row {i + 1}")
        _require(next(rows, None) is None, "Extra amplicon output rows")
    report.update(status="PASS", input_sha256=_hash(path),
                  output_sha256={name: _hash(root / name) for name in ("barcodes.tsv", "amplicons.tsv")})
    return report
