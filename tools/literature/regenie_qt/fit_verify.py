#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Replay quantitative step 1 and step 2 against reference.py's synthetic REGENIE 4.1.3 results."""
import argparse
from decimal import Decimal, InvalidOperation
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
from verify import CASES, FIXTURES, HERE, check_fixtures, compare, make_masked, sha

VERSION = "4.1.3"
PANEL = FIXTURES / "example_3chr"
CHROMOSOMES = tuple(str(i) for i in range(1, 24))


def read_loco(path, roster):
    """Validate the entire example roster, including chromosomes absent from the BED."""
    rows = {}
    with path.open(encoding="utf-8") as stream:
        header = stream.readline().split()
        keys = header[1:]
        if header[:1] != ["FID_IID"] or len(keys) != len(roster) or set(keys) != roster:
            raise ValueError(f"{path.name}: expected FID_IID and every FAM key exactly once")
        for line, text in enumerate(stream, 2):
            fields = text.split()
            if len(fields) != len(header) or fields[0] not in CHROMOSOMES or fields[0] in rows:
                raise ValueError(f"{path.name} line {line}: invalid or repeated chromosome or wrong width")
            row = {}
            for key, token in zip(keys, fields[1:]):
                try:
                    value = Decimal(token)
                except InvalidOperation as exc:
                    raise ValueError(f"{path.name} line {line}, {key}: invalid prediction {token!r}") from exc
                if not value.is_finite():
                    raise ValueError(f"{path.name} line {line}, {key}: nonfinite prediction")
                row[key] = value
            rows[fields[0]] = row
    if set(rows) != set(CHROMOSOMES):
        raise ValueError(f"{path.name}: expected a LOCO row for every chromosome 1 through 23")
    return rows


def compare_loco(control, output, roster):
    expected = read_loco(control, roster)
    actual = read_loco(output, roster)
    maximum = Decimal(0)
    exact = failed = 0
    worst = None
    for chrom in CHROMOSOMES:
        for key, x in expected[chrom].items():
            y = actual[chrom][key]
            delta = abs(x - y)
            maximum = max(maximum, delta)
            exact += int(delta == 0)
            # Match verify.compare's allowance for six-digit reference printing.
            bound = Decimal("1e-9")
            if x:
                bound += Decimal("0.51").scaleb(x.adjusted() - 5)
            if delta > bound:
                failed += 1
                if worst is None or delta > worst[0]:
                    worst = (delta, chrom, key, x, y, bound)
    if failed:
        delta, chrom, key, x, y, bound = worst
        raise ValueError(f"{control.name}: {failed} LOCO mismatches. Maximum absolute error {maximum}. "
                         f"Largest failing error {delta} exceeds {bound} at chromosome {chrom}, "
                         f"sample {key}, reference {x}, Java {y}")
    return dict(samples=len(roster), chromosomes=len(expected), cells=len(roster) * len(expected),
                exact_values=exact, max_abs_error=float(maximum), control_sha256=sha(control),
                output_sha256=sha(output))


def invoke(args, dest, method, panel, order, *options):
    command = [args.java, "-jar", args.jar, "regenie-tools", "--method", method,
               "--genotypes", panel, "--phenotype-columns", "Y1", "--genome-build", "b37",
               "--allele-order", order, *options, "--out", dest, "--no-config", "--no-log"]
    proc = subprocess.run(list(map(str, command)), cwd=dest.parent, capture_output=True,
                          timeout=240, text=True, errors="replace")
    if proc.returncode:
        message = (proc.stderr or proc.stdout).strip()[-800:]
        warning = dest / "WARNINGS.md"
        if warning.is_file():
            message += "\n" + warning.read_text(encoding="utf-8", errors="replace")[:1000]
        raise ValueError(f"{dest.name}: Java exit {proc.returncode}. {message}")


def replay(args, source, root):
    ids = ["_".join(line.split()[:2]) for line in PANEL.with_suffix(".fam").read_text().splitlines()]
    roster = set(ids)
    if len(ids) != 500 or len(roster) != len(ids):
        raise ValueError("Expected 500 distinct FID_IID keys in the REGENIE example")
    results = {}
    for kind in ("raw", "rint"):
        fit = root / kind
        invoke(args, fit, "qt-fit-java", PANEL, "last", "--phenotypes", FIXTURES / "phenotype.txt",
               "--covariates", FIXTURES / "covariates.txt", "--covariate-columns", "V1,V2,V3",
               "--block-size", "100", "--folds", "5", "--rint", str(kind == "rint").lower())
        loco = fit / "predictions/p0.loco"
        if not loco.is_file() or not (fit / "regenie-model.json").is_file():
            raise ValueError(f"{kind}: missing Java prediction file or model metadata")
        results[kind] = compare_loco(source / (kind + ".loco"), loco, roster)

    masked = make_masked(FIXTURES, root)
    masked_hash = sha(masked.with_suffix(".bed"))
    associations = {}
    for case, kind, order, mac in CASES:
        dest = root / ("test-" + case)
        genotypes = masked if case == "masked" else PANEL
        invoke(args, dest, "qt-java", genotypes, order, "--min-mac", mac, "--model", root / kind)
        control = source / (case + ".regenie")
        output = dest / "results.tsv"
        if not output.is_file():
            raise ValueError(f"{case}: missing Java association table")
        try:
            count, errors = compare(control, output)
        except ValueError as exc:
            raise ValueError(f"Association case {case}: {exc}") from exc
        if count != (490 if case == "masked" else 500):
            raise ValueError(f"{case}: unexpected number of ordered associations ({count})")
        associations[case] = dict(fit=kind, allele_order=order, min_mac=mac, rows=count,
                                  control_sha256=sha(control), output_sha256=sha(output),
                                  max_abs_errors=errors)
    if set(associations) != {"default", "first", "masked", "rint"}:
        raise ValueError("The reference case set changed")
    if sha(masked.with_suffix(".bed")) != masked_hash:
        raise ValueError("Masked panel changed during validation")
    for kind in ("raw", "rint"):
        if sha(root / kind / "predictions/p0.loco") != results[kind]["output_sha256"]:
            raise ValueError(f"{kind}: fitted predictions changed during replay")
    results["associations"] = associations
    return results, masked_hash


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    for name in ("jar", "reference", "report"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    if args.report.exists():
        raise ValueError("Choose a new --report file")
    java = shutil.which(args.java)
    if not java:
        raise FileNotFoundError(2, "Missing Java executable", args.java)
    args.java = Path(java).resolve(strict=True)
    args.jar = args.jar.resolve(strict=True)
    source = args.reference.resolve(strict=True) / VERSION
    check_fixtures(FIXTURES)
    files = dict(jar=args.jar, verifier=Path(__file__), comparator=HERE / "verify.py",
                 generator=HERE / "reference.py", releases=HERE / "releases.json",
                 fixtures=FIXTURES / "provenance.json")
    controls = [source / (case + ".regenie") for case, *_ in CASES]
    controls.extend(source / (kind + ".loco") for kind in ("raw", "rint"))
    hashes = {name + "_sha256": sha(path) for name, path in files.items()}
    originals = {path: sha(path) for path in controls}
    with tempfile.TemporaryDirectory(prefix="regenie-qt-fit-") as tmp:
        cases, masked_hash = replay(args, source, Path(tmp).resolve())
    check_fixtures(FIXTURES)
    if any(hashes[name + "_sha256"] != sha(path) for name, path in files.items()) or any(
            sha(path) != value for path, value in originals.items()):
        raise ValueError("JAR, verifier, reference files or fixtures changed during validation")
    total = sum(v["rows"] for v in cases["associations"].values())
    predictions = sum(cases[kind]["cells"] for kind in ("raw", "rint"))
    report = dict(**hashes, version=VERSION, synthetic=True, masked_bed_sha256=masked_hash,
                  reference_significant_digits=6, total_predictions=predictions, total_rows=total,
                  tolerance="For six-digit reference printing, permit 1e-9 plus 0.51 units of "
                            "the sixth significant digit, with the absolute term alone at zero.",
                  cases=cases)
    with args.report.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    print(f"Verified {predictions} LOCO predictions and {total} ordered associations.")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as failure:
        print(f"SKIP3. Missing {failure.filename}. Restore Java, JAR, fixtures and reference.py controls.",
              file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError, ArithmeticError, subprocess.TimeoutExpired) as failure:
        print(f"FAIL2. {failure}. Check inputs and rerun with a new report path.", file=sys.stderr)
        sys.exit(2)
