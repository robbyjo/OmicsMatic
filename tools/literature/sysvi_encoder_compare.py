"""Compare SysVI posterior means on identical cells and latent axes."""
import argparse
import csv
import hashlib
import json
import math
from itertools import zip_longest
from pathlib import Path


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def compare(expected, actual, atol=1e-4):
    if not math.isfinite(atol) or atol < 0:
        raise ValueError("Supply a finite, nonnegative absolute tolerance")
    seen = set()
    squares = 0.0
    maximum = 0.0
    discrepancies = 0
    with expected.open(encoding="utf-8", newline="") as exp, actual.open(encoding="utf-8", newline="") as obs:
        left, right = (csv.reader(handle, delimiter="\t") for handle in (exp, obs))
        header = next(left, None)
        if not header or len(header) < 2 or header != next(right, None) or header[0] != "cell":
            raise ValueError("Missing or unequal cell and latent coordinate columns")
        dims = len(header) - 1
        if header[1:] != [f"latent_{i+1}" for i in range(dims)]:
            raise ValueError("Unrecognized latent column names or order")
        for row, (a, b) in enumerate(zip_longest(left, right), 1):
            if a is None or b is None or len(a) != len(header) or len(b) != len(header):
                raise ValueError(f"Missing cells or unequal coordinate widths at row {row}")
            if not a[0] or a[0] != b[0] or a[0] in seen:
                raise ValueError(f"Duplicate, empty or unequal cell identifier at row {row}")
            seen.add(a[0])
            for x, y in zip(a[1:], b[1:]):
                error = abs(float(x) - float(y))
                if not math.isfinite(error):
                    raise ValueError(f"Nonfinite coordinate at row {row}")
                discrepancies += error > atol
                maximum = max(maximum, error)
                squares += error * error
    if not seen:
        raise ValueError("Empty posterior mean matrices")
    n = len(seen) * dims
    return dict(cells=len(seen), dimensions=dims, coordinates=n,
                identical_cell_ids_and_order=True, absolute_tolerance=atol,
                coordinates_exceeding_tolerance=discrepancies, max_absolute_error=maximum,
                rmse=math.sqrt(squares/n), upstream_tsv_sha256=digest(expected), java_tsv_sha256=digest(actual))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("expected", type=Path, help="Original fitted or reloaded upstream latent.tsv")
    parser.add_argument("actual", type=Path, help="Java encoder latent.tsv")
    parser.add_argument("--atol", type=float, default=1e-4)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = compare(args.expected, args.actual, args.atol)
    formatted = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.output:
        with args.output.open("x", encoding="utf-8", newline="\n") as out:
            out.write(formatted)
    print(formatted, end="")
    if result["coordinates_exceeding_tolerance"]:
        raise SystemExit("FAIL. Inspect the maximum error, query normalization and encoder/model pairing.")
