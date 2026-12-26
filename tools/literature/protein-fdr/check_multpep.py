#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare uncapped scores from check_scores.py with the original upstream scoring class."""
import argparse
import csv
import json
import math
from pathlib import Path
import sys

from check_scores import ABS_TOL, REL_TOL, assignments, calibrate, references, require, sha, table

WHEEL_SHA256 = "fb4107d94f10f14616b29b84b62a987578b31c938d7f0e51ebda836dbc221fdf"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("wheel", "refs", "checks", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "Choose a new output JSON")
    require(sha(args.wheel) == WHEEL_SHA256, "Use the pinned Picked Group FDR 0.10.1 wheel")
    sys.path.insert(0, str(args.wheel.resolve()))
    import numpy
    from picked_group_fdr import fdr, scoring
    require(Path(scoring.__file__).is_relative_to(args.wheel.resolve()), "Wrong scoring module")
    pins = references(args.refs)
    groups = list(table(args.refs / "proteinGroups.txt"))
    mappings, counts = assignments(args.refs, groups)
    divisor = calibrate(groups, mappings["razor"])["divisor"]
    modes = {}
    for mode in ("razor", "unique", "all", "calibrated"):
        model = scoring.MultPEPScore()
        model.div = divisor if mode == "calibrated" else 1.0
        peps = mappings["razor" if mode == "calibrated" else mode]
        errors = []
        for group, row in zip(groups, table(args.checks / mode / "scores.tsv"), strict=True):
            gid = group["id"]
            require(row["id"] == gid, f"Different group in {mode}")
            selected = [] if group["Only identified by site"] else peps[gid]
            if not selected:
                require(row["raw_score"] == "NA" and row["status"] != "SCORED", f"Exclusion {gid}")
                continue
            # Each peptide is already distinct. Use anonymous identifiers.
            expected = float(model.calculate_score([(p, str(i), []) for i, p in enumerate(selected)]))
            actual = float(row["raw_score"])
            require(math.isclose(actual, expected, rel_tol=REL_TOL, abs_tol=ABS_TOL),
                    f"Score mismatch for group {gid} in {mode}")
            errors.append(abs(actual - expected))
        modes[mode] = dict(rows=len(errors), max_abs_difference=max(errors), divisor=model.div)
    require(sha(args.wheel) == WHEEL_SHA256 and references(args.refs) == pins, "Source changed")
    report = dict(modes=modes, wheel_sha256=WHEEL_SHA256, version="0.10.1",
                  numpy=numpy.__version__, input_sha256=pins, counts=counts)
    with args.out.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print("PASS. Compared all four uncapped score series. Upstream protein inference and search were skipped.")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, ImportError) as exc:
        print("SKIP3. Restore the public exports, score tables, wheel and NumPy.", exc, file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, ArithmeticError, csv.Error, KeyError, AttributeError) as exc:
        print("FAIL2. Check the pinned files and comparisons. Use a fresh destination.", exc, file=sys.stderr)
        sys.exit(2)
