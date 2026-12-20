# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the P042 research filters on synthetic caller-specific evidence.

Requires Python 3.11+. Exact decimal comparisons preserve the published upper
bound for tumour VAF. These controls do not test variant calling or CancerVision.
"""
import argparse
from collections import Counter
from decimal import Decimal
import hashlib
from itertools import product
import json
from operator import ge, le
from pathlib import Path
import shutil
import subprocess
import tempfile


INPUT = "pair allele caller tumor_alt normal_alt mq tumor_vaf panel_af".split()
OUTPUT = INPUT + [field + "_check" for field in INPUT[3:]] + ["decision"]
RULES = ((ge, Decimal("2")), (le, Decimal("1")), (ge, Decimal("15")),
         (le, Decimal("0.05")), (le, Decimal("0.01")))
PAIR = "PRIVATEPAIR193"
ALLELE = "PRIVATEALLELE641"
MISSING = "-"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def expected(row):
    checks = []
    for value, (compare, cutoff) in zip(row[3:], RULES, strict=True):
        if value == MISSING:
            checks.append("UNASSESSABLE")
        else:
            checks.append("PASS" if compare(Decimal(value), cutoff) else "FAIL")
    # A known failed criterion is decisive even when other evidence is absent.
    overall = next(state for state in ("FAIL", "UNASSESSABLE", "PASS") if state in checks)
    return (*row, *checks, overall)


def grid():
    # Immediate decimal neighbours intentionally round together in binary64.
    counts = (MISSING, "0", "1", "2", "3")
    qualities = (MISSING, "14.99999999999999999999", "15", "15.00000000000000000001", "255")
    tumor = (MISSING, "0.04999999999999999999", "0.05", "0.05000000000000000001", "1")
    panel = (MISSING, "0.00999999999999999999", "0.01", "0.01000000000000000001", "1")
    for i, values in enumerate(product(counts, counts, qualities, tumor, panel)):
        yield (f"{PAIR}{i:04d}", ALLELE, ("Strelka2", "Mutect2")[i % 2], *values)
    # Vary one component of the key at a time. Never collapse discordant callers.
    yield (PAIR, ALLELE, "Mutect2", "2", "1", "1.5e1", "5e-2", "1e-2")
    yield (PAIR, ALLELE, "Strelka2", "2", "1", "15", "5.000000000000000001e-2", "0")
    yield (PAIR, ALLELE + "B", "Mutect2", "9223372036854775807", "0", "255", "0", "0")
    yield (PAIR + "B", ALLELE, "Mutect2", "3", "9223372036854775807", "0", "0", "0")
    yield (PAIR + "C", ALLELE, "Strelka2", "2", "0", "15", MISSING, "0.01")


def table(rows, header=INPUT):
    return ("\t".join(header) + "\n" + "".join("\t".join(row) + "\n" for row in rows)).encode("ascii")


def invalid_cases():
    # A valid row before the bad one tests rollback after work has already begun.
    good = (PAIR, ALLELE, "Mutect2", "2", "1", "15", "0.05", "0.01")
    second = (PAIR + "B", *good[1:])
    yield "wrong_header", table([good], INPUT[:-1] + ["wrong"])
    yield "duplicate_key", table([good, (*good[:3], "1", *good[4:])])
    yield "short_row", table([good, second[:-1]])
    yield "extra_field", table([good, (*second, "extra")])
    for name, changes in [
        ("empty_pair", {"pair": ""}),
        ("missing_allele", {"allele": MISSING}),
        ("space_in_allele", {"allele": ALLELE + " B"}),
        ("unknown_caller", {"caller": "Other"}),
        ("negative_count", {"tumor_alt": "-1"}),
        ("fractional_count", {"normal_alt": "1.5"}),
        ("count_overflow", {"tumor_alt": "9223372036854775808"}),
        ("empty_metric", {"mq": ""}),
        ("negative_mq", {"mq": "-0.01"}),
        ("mq_over_limit", {"mq": "255.00000000000000000001"}),
        ("nonfinite_mq", {"mq": "NaN"}),
        ("negative_vaf", {"tumor_vaf": "-1e-20"}),
        ("vaf_over_limit", {"tumor_vaf": "1.00000000000000000001"}),
        ("percent_vaf", {"tumor_vaf": "5%"}),
        ("nonfinite_panel", {"panel_af": "Infinity"}),
        ("invalid_after_fail", {"tumor_alt": "0", "panel_af": "1.01"}),
    ]:
        changed = dict(zip(INPUT, second, strict=True))
        changed.update(changes)
        yield name, table([good, [changed[key] for key in INPUT]])


def verify(root, command, name, data, rows=None):
    case = root / name
    case.mkdir()
    source, output = case / "input.tsv", case / "result"
    if data is not None:
        source.write_bytes(data)
    if rows is None:
        status, code = ("skipped", 3) if data is None else ("failed", 2)
    else:
        status, code = ("completed" if rows else "no_result"), 0
    p = subprocess.run([*command, "--input", source, "--out", output, "--no-log", "--no-config"],
                       cwd=case, capture_output=True, timeout=180)
    assert p.returncode == code, (name, "expected exit", code, "got", p.returncode)
    assert (source.read_bytes() if source.exists() else None) == data, (name, "input changed")
    raw_status = (output / "analysis-status.json").read_bytes()
    info = json.loads(raw_status)
    assert (info["status"], info["exit_code"]) == (status, code), (name, "status")
    warnings = (output / "WARNINGS.md").read_bytes()
    assert warnings.strip(), (name, "empty warnings")
    for channel in (p.stdout, p.stderr, warnings, raw_status):
        assert PAIR.encode() not in channel and ALLELE.encode() not in channel, (name, "identifier in diagnostics")
    marker = {"failed": b"FAIL2", "skipped": b"SKIP3", "no_result": b"NO_RESULT"}.get(status)
    if marker:
        assert marker in warnings, (name, "missing diagnostic")
    result = dict(status=status, exit_code=code, input_rows=data.count(b"\n") - 1 if data else 0, rows=0)
    path = output / "decisions.tsv"
    if code:
        assert not path.exists(), (name, "unexpected partial decisions")
        return result
    lines = path.read_text(encoding="utf8").splitlines()
    assert len(lines) == len(rows) + 1 and lines[0].split("\t") == OUTPUT, (name, "header or count")
    totals = Counter()
    for i, (line, row) in enumerate(zip(lines[1:], rows, strict=True), 1):
        wanted = expected(row)
        assert tuple(line.split("\t")) == wanted, (name, "incorrect evidence, order or verdict", i)
        totals[wanted[-1]] += 1
    if rows:
        assert set(totals) == {"PASS", "FAIL", "UNASSESSABLE"}
    result.update(rows=len(rows), decisions=totals, decisions_sha256=sha(path))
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
    command = [paths["java"], "-jar", paths["jar"], "p042-somatic-qc"]
    cases = {}
    with tempfile.TemporaryDirectory(prefix="p042-somatic-qc-") as tmp:
        root = Path(tmp)
        rows = list(grid())
        cases["threshold_grid"] = verify(root, command, "threshold_grid", table(rows), rows)
        cases["header_only"] = verify(root, command, "header_only", table([]), [])
        for name, data in invalid_cases():
            cases[name] = verify(root, command, name, data)
        cases["missing_input"] = verify(root, command, "missing_input", None)
    assert hashes == {key + "_sha256": sha(path) for key, path in paths.items()}, "Verification input changed"
    report = dict(status="verified", method="P042 synthetic evidence, independent decimal comparisons",
                  cases=cases, rows=len(rows), **hashes)
    with args.out.open("x", encoding="utf8", newline="\n") as f:
        json.dump(report, f, indent=2, sort_keys=True)
        f.write("\n")


if __name__ == "__main__":
    main()
