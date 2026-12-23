"""Compare native and original exact PLINK PCA reports without permuting PCs or rows."""
# SPDX-License-Identifier: GPL-3.0-or-later
import csv
import json
import math
from pathlib import Path

import numpy as np


SAMPLES = "fid iid upstream_fid upstream_iid recorded_FAM_founder fitted frequency_reference"
VARIANTS = ("variant upstream_variant counted_allele other_allele frequency_reference_called "
            "frequency_reference_missing counted_alleles frequency fitted_called fitted_missing status")
WEIGHTS = ("variant upstream_variant chromosome allele_order_convention first_allele "
           "second_allele counted_allele")
PROJECTION = "variant chromosome counted_allele other_allele frequency reference_called"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def table(directory, name, fields, components=0):
    header = fields.split() + [f"PC{i+1}" for i in range(components)]
    with (directory / (name + ".tsv")).open(newline="", encoding="utf-8") as stream:
        reader = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        require(next(reader, None) == header, f"{name} header differs")
        rows = list(reader)
    require(rows and all(len(r) == len(header) and all(r) for r in rows),
            f"{name} is empty or has incomplete rows")
    return rows


def numbers(rows, start, name):
    values = np.array([r[start:] for r in rows], dtype=np.float64)
    require(np.isfinite(values).all(), f"{name} contains nonfinite values")
    return values


def half_unit(values):
    """Half a last place at PLINK's six significant digits, even if trailing zeros were omitted."""
    magnitude = np.abs(values)
    nonzero = magnitude > 0
    error = np.zeros_like(magnitude)
    error[nonzero] = 0.5 * np.power(10.0, np.floor(np.log10(magnitude[nonzero])) - 5)
    return error


def compare_fields(native, original, name, tolerance):
    require(native.shape == original.shape, f"{name} dimensions differ")
    error = np.abs(native - original)
    # At powers of ten, rounding up can increase the exponent of the printed value.
    radius = np.minimum(half_unit(native), half_unit(original))
    bad = error > radius + tolerance
    if bad.any():
        where = tuple(int(i) + 1 for i in np.unravel_index(int(np.argmax(bad)), bad.shape))
        raise ValueError(f"{name} exceeds printed precision at {where}")
    return float(error.max())


def orthogonality(vectors, printed):
    error = np.abs(vectors.T @ vectors - np.eye(vectors.shape[1]))
    if printed:
        radius = half_unit(vectors)
        term = np.abs(vectors).T @ radius
        bound = term + term.T + radius.T @ radius + 64 * len(vectors) * np.finfo(float).eps
    else:
        bound = 1e-9
    require(np.isfinite(error).all() and np.all(error <= bound),
            "PCA columns are not normalized and mutually orthogonal")
    return float(error.max())


def ledgers(native, original):
    samples = table(native, "sample-reference", SAMPLES)
    require(samples == table(original, "sample-reference", SAMPLES), "Sample identities or masks differ")
    for start in (0, 2):
        require(len({tuple(r[start:start+2]) for r in samples}) == len(samples),
                "Duplicate sample identity")
    require(all(flag in ("true", "false") for r in samples for flag in r[4:]), "Invalid sample flags")
    fitted = [r[:2] for r in samples if r[5] == "true"]
    reference = sum(r[6] == "true" for r in samples)
    require(len(fitted) >= 2 and reference >= 2, "Insufficient sample counts")
    variants = table(native, "variant-reference", VARIANTS)
    require(variants == table(original, "variant-reference", VARIANTS), "Variant reference rows differ")
    for column in (0, 1):
        require(len({r[column] for r in variants}) == len(variants), "Duplicate marker identity")
    for r in variants:
        called, missing, copies = map(int, r[4:7])
        n, excluded = map(int, r[8:10])
        require(r[10] == "ADMITTED" and r[2] != r[3], "Bad allele pair or marker admission")
        require(called >= 2 and missing >= 0 and called + missing == reference
                and n > 0 and excluded >= 0 and n + excluded == len(fitted),
                "Variant call counts disagree with masks")
        require(0 < copies < 2 * called and float(r[7]) == copies / (2 * called),
                "Variant frequency disagrees with counted alleles")
    return fitted, reference, variants


def eigenvalues(native, original, n):
    left, right = [table(path, "eigenvalues", "component eigenvalue") for path in (native, original)]
    k = len(left)
    require(k == len(right) and 1 <= k <= n, "PCA component counts differ")
    order = [str(i + 1) for i in range(k)]
    for rows in (left, right):
        require([r[0] for r in rows] == order, "Unexpected PC order")
    values = numbers(left, 1, "native eigenvalues")[:, 0]
    printed = numbers(right, 1, "original eigenvalues")[:, 0]
    require(np.all(printed > 0) and np.all(np.diff(printed) < 0),
            "Original eigenvalues must be positive, ordered and untied")
    spectrum = table(native, "spectrum", "component eigenvalue retained")
    require(len(spectrum) == n and all(r[0] == str(i + 1) and r[2] == str(i < k).lower()
                                      for i, r in enumerate(spectrum)), "Invalid full spectrum metadata")
    full = np.array([r[1] for r in spectrum], dtype=np.float64)
    require(np.isfinite(full).all() and np.all(np.diff(full) <= 0) and np.array_equal(full[:k], values)
            and values[-1] > 0, "Invalid native spectrum")
    require(np.all(-np.diff(full[:k+1]) > 1e-8 * np.max(np.abs(full))),
            "Native retained eigenspaces are tied or too close for individual PC comparison")
    return values, compare_fields(values, printed, "eigenvalues", 1e-10)


def coordinates(native, original, fitted, k):
    left, right = [table(path, "eigenvectors", "fid iid", k) for path in (native, original)]
    for rows in (left, right):
        require([r[:2] for r in rows] == fitted, "Fitted sample identities or order differ")
    a = numbers(left, 2, "native coordinates")
    b = numbers(right, 2, "original coordinates")
    native_error = orthogonality(a, False)
    original_error = orthogonality(b, True)
    signs = np.sign(np.sum(a * b, axis=0))
    require(np.all(np.abs(signs) == 1), "Could not align component signs")
    error = compare_fields(a * signs, b, "coordinates", 1e-9)
    return signs, error, native_error, original_error


def weights(native, original, profile, variants, values, signs):
    k, m = len(values), len(variants)
    left, right = [table(path, "variant-weights", WEIGHTS, k) for path in (native, original)]
    linear = table(native, "projection-weights", PROJECTION, k)
    legacy = profile == "plink1"
    count = m if legacy else 2 * m
    require(len(left) == len(right) == count and len(linear) == m, "Unexpected PCA weight dimensions")
    for i, row in enumerate(variants):
        variant, staged, a1, a2 = row[:4]
        chrom = linear[i][1]
        require(linear[i][:6] == [variant, chrom, a1, a2, row[7], row[4]],
                "Projection weight metadata differs from frequency ledger")
        prefix = [variant, staged, chrom]
        if legacy:
            expected = [prefix + ["PLINK1_A1_A2", a1, a2, a1]]
        else:
            expected = [prefix + ["PLINK2_REF_ALT", a2, a1, allele] for allele in (a2, a1)]
        for j, identity in enumerate(expected):
            index = i * len(expected) + j
            require(left[index][:7] == right[index][:7] == identity,
                    f"Unexpected marker or allele orientation on weight row {index+1}")
    a = numbers(left, 7, "native weights")
    b = numbers(right, 7, "original weights")
    # Projection uses Z v / (M lambda), whereas PLINK1 uses Z v / sqrt(lambda).
    converted = numbers(linear, 6, "projection weights") * m * np.sqrt(values)
    if not legacy:
        converted = np.stack((converted / 2, -converted / 2), axis=1).reshape(count, k)
        require(np.array_equal(b[::2], -b[1::2]), "Original REF and ALT weights are not opposites")
    require(np.allclose(a, converted, atol=1e-13, rtol=1e-13), "Incorrect native weight scaling")
    return count, compare_fields(a * signs, b, "variant weights", 1e-9)


def compare(native: Path, original: Path, profile: str) -> dict:
    """Validate one pair of exact-fit output directories, reporting aggregate diagnostics only."""
    require(profile in ("plink1", "plink2"), "Select plink1 or plink2")
    status = json.loads((native / "analysis-status.json").read_text(encoding="utf-8"))
    require(status.get("exit_code") == 0 and status.get("status") in ("completed", "completed-with-warnings"),
            "Native PCA did not complete")
    status = json.loads((original / "analysis-status.json").read_text(encoding="utf-8"))
    require(status.get("status") == "passed-with-review-warnings", "Original PCA did not complete")
    fitted, reference, variants = ledgers(native, original)
    values, eigen_error = eigenvalues(native, original, len(fitted))
    signs, coordinate_error, native_orth, original_orth = coordinates(native, original, fitted, len(values))
    count, weight_error = weights(native, original, profile, variants, values, signs)
    return dict(samples=len(fitted), reference_samples=reference, variants=len(variants),
                components=len(values), weight_rows=count, sign_flips=int(np.count_nonzero(signs < 0)),
                max_eigenvalue_error=eigen_error, max_coordinate_error=coordinate_error,
                max_weight_error=weight_error, max_native_orthogonality_error=native_orth,
                max_original_orthogonality_error=original_orth,
                numeric_fields=(1 + len(fitted) + count) * len(values))
