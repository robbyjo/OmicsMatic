# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline synthetic checks of the human WGS quality criteria in R047, supplement paragraph 2278.

Requires Python 3.11+. The oracle uses exact rational arithmetic. No hosted
workflow, cloud credentials, participant data or external service is needed.
"""
import argparse
from collections import Counter
from fractions import Fraction
import hashlib
from itertools import product
import json
from pathlib import Path
import shutil
import subprocess
import tempfile


INPUT = "sample freemix double_error_fraction coverage_15x proper_pairs min_length nrd".split()
OUTPUT = "sample contamination coverage pairs length phase2 identity".split()
MISSING = "-"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verdict(ok):
    return "PASS" if ok else "FAIL"


def expected(freemix, error, coverage, pairs, length, nrd):
    # Convert fractions to percentages by exact multiplication. Keeping these
    # separate catches the different 95% comparisons for coverage and pairs.
    percent = Fraction(freemix) * 100
    if percent < 1:
        contamination = "PASS"
    elif percent >= 5:
        contamination = "FAIL"
    elif error == MISSING:
        contamination = "MISSING"
    else:
        contamination = verdict(Fraction(error) * 500 < 1)
    quality = (contamination, verdict(Fraction(coverage) * 100 >= 95),
               verdict(Fraction(pairs) * 100 > 95), verdict(int(length) > 100))
    failed = {field for field, result in zip(OUTPUT[1:5], quality, strict=True) if result == "FAIL"}
    if failed - {"coverage"}:
        phase = "FAIL"
    elif contamination == "MISSING":
        phase = "HOLD"
    elif failed:
        phase = "TOP_UP"
    else:
        phase = "PROCEED"
    if phase != "PROCEED":
        assert nrd == MISSING
        identity = "NOT_REACHED"
    else:
        identity = "MISSING" if nrd == MISSING else verdict(Fraction(nrd) * 100 < 2)
    return (*quality, phase, identity)


def grid():
    # Decimal neighbors intentionally closer than the spacing of binary64.
    mix = ["0", "0.00999999999999999999", "0.01", "0.01000000000000000001",
           "0.04999999999999999999", "0.05", "0.05000000000000000001", "1"]
    error = [MISSING, "0", "0.00199999999999999999", "0.002", "0.00200000000000000001", "1"]
    rate = ["0", "0.94999999999999999999", "0.95", "0.95000000000000000001", "1"]
    identities = [MISSING, "0", "0.01999999999999999999", "0.02", "0.02000000000000000001", "1"]
    for values in product(mix, error, rate, rate, ["99", "100", "101"]):
        phase = expected(*values, MISSING)[-2]
        for nrd in (identities if phase == "PROCEED" else [MISSING]):
            yield (*values, nrd)
    yield ("1e-2", "1.99e-3", "95e-2", "9.6e-1", "151", "1e-2")
    for ratio in ("2/1001", "1/500", "2/1000", "2/999"):
        yield ("0.01", ratio, "0.95", "0.96", "151", MISSING)


def table(header, rows):
    return ("\t".join(header) + "\n" + "".join("\t".join(row) + "\n" for row in rows)).encode("ascii")


def invalid_cases():
    # A good first row checks that a later error cannot publish partial decisions.
    good = ("S1", "0.02", "0.001", "0.95", "0.96", "150", "0.01")
    yield "wrong_header", table(INPUT[:-1] + ["wrong"], [good])
    yield "duplicate_sample", table(INPUT, [good, good])
    yield "short_row", table(INPUT, [good, ("S2", *good[1:-1])])
    yield "extra_field", table(INPUT, [good, ("S2", *good[1:], "extra")])
    for name, changes in [
        ("missing_freemix", {"freemix": MISSING}),
        ("invalid_number", {"freemix": "bad"}),
        ("negative_coverage", {"coverage_15x": "-0.001"}),
        ("percent_instead_of_fraction", {"proper_pairs": "96"}),
        ("nonfinite_error", {"double_error_fraction": "NaN"}),
        ("invalid_unused_error", {"freemix": "0", "double_error_fraction": "1.01"}),
        ("zero_denominator", {"double_error_fraction": "1/0"}),
        ("ratio_out_of_range", {"double_error_fraction": "501/500"}),
        ("fractional_length", {"min_length": "100.5"}),
        ("invalid_nrd", {"nrd": "1.01"}),
        ("nrd_after_fail", {"proper_pairs": "0.95"}),
        ("nrd_after_hold", {"double_error_fraction": MISSING}),
        ("nrd_after_top_up", {"coverage_15x": "0.94"}),
    ]:
        changed = dict(zip(INPUT, good, strict=True), sample="S2", **changes)
        yield name, table(INPUT, [good, [changed[key] for key in INPUT]])


def verify(root, command, name, data, decisions=None):
    case = root / name
    case.mkdir()
    source, output = case / "input.tsv", case / "result"
    if data is not None:
        source.write_bytes(data)
    code = 0 if decisions is not None else (3 if data is None else 2)
    status = {0: "completed", 2: "failed", 3: "skipped"}[code]
    p = subprocess.run([*command, "--input", source, "--out", output, "--no-log", "--no-config"],
                       cwd=case, capture_output=True, timeout=180)
    assert p.returncode == code, (name, "expected exit", code, "got", p.returncode)
    assert (source.read_bytes() if source.exists() else None) == data, (name, "input changed")
    info = json.loads((output / "analysis-status.json").read_bytes())
    assert (info["status"], info["exit_code"]) == (status, code), (name, "status")
    warnings = (output / "WARNINGS.md").read_text(encoding="utf8")
    result = dict(status=status, exit_code=code, input_rows=data.count(b"\n") - 1 if data else 0, rows=0)
    path = output / "decisions.tsv"
    if code:
        assert ("FAIL2" if code == 2 else "SKIP3") in warnings, (name, "missing diagnostic")
        assert not path.exists(), (name, "unexpected decisions")
        return result
    lines = path.read_text(encoding="utf8").splitlines()
    assert lines[0].split("\t") == OUTPUT and len(lines) == len(decisions) + 1, (name, "header or count")
    seen = set()
    for i, line in enumerate(lines[1:], 1):
        sample, *actual = line.split("\t")
        assert sample in decisions and sample not in seen, (name, "unexpected sample", i)
        seen.add(sample)
        assert tuple(actual) == decisions[sample], (name, "incorrect decision", i)
    assert seen == decisions.keys()
    phase = Counter(row[-2] for row in decisions.values())
    identity = Counter(row[-1] for row in decisions.values())
    assert set(phase) == {"FAIL", "HOLD", "TOP_UP", "PROCEED"}
    assert set(identity) == {"NOT_REACHED", "MISSING", "PASS", "FAIL"}
    result.update(rows=len(seen), phase2=phase, identity=identity, decisions_sha256=sha(path))
    return result


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if args.out.exists():
        raise SystemExit("Choose a new output JSON.")
    java = shutil.which(args.java)
    if not java:
        raise SystemExit("Supply a Java executable.")
    paths = dict(java=Path(java).resolve(), jar=args.jar.resolve(strict=True), verifier=Path(__file__))
    hashes = {key + "_sha256": sha(path) for key, path in paths.items()}
    command = [paths["java"], "-jar", paths["jar"], "seven-bridges-qc"]
    cases = {}
    with tempfile.TemporaryDirectory(prefix="seven-bridges-qc-") as tmp:
        root = Path(tmp)
        rows = [(f"S{i:05d}", *values) for i, values in enumerate(grid(), 1)]
        decisions = {sample: expected(*values) for sample, *values in rows}
        cases["threshold_grid"] = verify(root, command, "threshold_grid", table(INPUT, rows), decisions)
        for name, data in invalid_cases():
            cases[name] = verify(root, command, name, data)
        cases["missing_input"] = verify(root, command, "missing_input", None)
    assert hashes == {key + "_sha256": sha(path) for key, path in paths.items()}, "Verification input changed"
    report = dict(status="verified", method="R047 paragraph 2278, independent rational comparisons",
                  cases=cases, rows=len(decisions), **hashes)
    with args.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
