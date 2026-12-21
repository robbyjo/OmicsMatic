# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native quantitative associations to synthetic REGENIE controls from reference.py."""
import argparse
from decimal import Decimal, InvalidOperation
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
FIXTURES = HERE.parents[2] / "src/test/resources/regenie"
IDENTITY = ("CHROM", "GENPOS", "ID", "ALLELE0", "ALLELE1", "N", "TEST")
NUMERIC = ("A1FREQ", "BETA", "SE", "CHISQ", "LOG10P")
CASES = (("default", "raw", "last", 1), ("first", "raw", "first", 5),
         ("masked", "raw", "last", 50), ("rint", "rint", "last", 1))


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def check_fixtures(folder):
    manifest = folder / "provenance.json"
    if sha(manifest) != "946d7839bdebf28d53e156f07ed339194beefebed9175094675c1f286a5c60aa":
        raise ValueError("Restore the original REGENIE fixture manifest with LF line endings")
    pins = json.loads(manifest.read_bytes())["files"]
    for name in ("example_3chr.bed", "example_3chr.bim", "example_3chr.fam", "phenotype.txt", "covariates.txt"):
        if sha(folder / name) != pins[name]:
            raise ValueError(f"Changed REGENIE fixture {name}. Restore the original bytes")


def make_masked(fixtures, folder):
    from reference import mask_calls
    prefix = folder / "masked"
    prefix.with_suffix(".bed").write_bytes(mask_calls((fixtures / "example_3chr.bed").read_bytes()))
    for ext in (".fam", ".bim"):
        shutil.copyfile(fixtures / ("example_3chr" + ext), prefix.with_suffix(ext))
    return prefix


def rows(path, separator=None):
    with path.open(encoding="utf-8") as stream:
        header = stream.readline().rstrip("\r\n").split(separator)
        if len(set(header)) != len(header) or not set(IDENTITY + NUMERIC).issubset(header):
            raise ValueError(f"{path.name} has missing or duplicate columns: {header}")
        data = []
        for line, text in enumerate(stream, 2):
            fields = text.rstrip("\r\n").split(separator)
            if len(fields) != len(header):
                raise ValueError(f"{path.name} line {line}: expected {len(header)} columns, got {len(fields)}")
            data.append(dict(zip(header, fields)))
    if not data:
        raise ValueError(f"No association rows in {path.name}")
    return data


def compare(control, output):
    expected = rows(control)
    actual = rows(output, "\t")
    if len(expected) != len(actual):
        raise ValueError(f"Expected {len(expected)} ordered associations, got {len(actual)}")
    maxima = {key: Decimal(0) for key in NUMERIC}
    for line, (ref, result) in enumerate(zip(expected, actual), 2):
        location = f"line {line}, ID {ref['ID']}"
        for key in IDENTITY:
            if ref[key] != result[key]:
                raise ValueError(f"{location}, {key}: expected {ref[key]!r}, got {result[key]!r}")
        for key in NUMERIC:
            detail = f"{location}, {key}: reference {ref[key]!r}, Java {result[key]!r}"
            try:
                x, y = Decimal(ref[key]), Decimal(result[key])
            except InvalidOperation as exc:
                raise ValueError(f"{detail}. Expected decimal numbers") from exc
            if not x.is_finite() or not y.is_finite():
                raise ValueError(f"{detail}. Expected finite values")
            # One unit in the sixth significant digit is 10^(floor(log10(abs(x))) - 5).
            # At zero only the absolute floor applies.
            tolerance = Decimal("1e-9")
            if x:
                tolerance += Decimal("0.51").scaleb(x.adjusted() - 5)
            delta = abs(x - y)
            if delta > tolerance:
                raise ValueError(f"{detail}. Absolute error {delta} exceeds {tolerance}")
            maxima[key] = max(maxima[key], delta)
    return len(expected), {key: float(value) for key, value in maxima.items()}


def run_case(args, version, case, kind, order, mac, masked):
    source = args.controls / version
    control = source / (case + ".regenie")
    loco = source / (kind + ".loco")
    control_hash, loco_hash = sha(control), sha(loco)
    dest = args.out / (version + "-" + case)
    genotypes = masked if case == "masked" else args.fixtures / "example_3chr"
    command = [args.java, "-jar", args.jar, "regenie-tools", "--method", "qt-java",
               "--genotypes", genotypes,
               "--phenotypes", args.fixtures / "phenotype.txt", "--phenotype-columns", "Y1",
               "--covariates", args.fixtures / "covariates.txt", "--covariate-columns", "V1,V2,V3",
               "--loco", loco, "--allele-order", order, "--min-mac", str(mac),
               "--rint", "true" if kind == "rint" else "false",
               "--out", dest]
    process = subprocess.run(command, cwd=args.out, timeout=180, capture_output=True, text=True, errors="replace")
    if process.returncode:
        reason = (process.stderr or process.stdout).strip()[-800:]
        raise ValueError(f"Java exit {process.returncode}. Review {dest}/WARNINGS.md. {reason}")
    output = dest / "results.tsv"
    if not output.is_file():
        raise ValueError(f"Java produced no {output}")
    count, errors = compare(control, output)
    if sha(control) != control_hash or sha(loco) != loco_hash:
        raise ValueError("Control inputs changed during validation")
    return dict(version=version, case=case, rows=count, control_sha256=control_hash,
                loco_sha256=loco_hash, output_sha256=sha(output), max_abs_errors=errors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "controls", "out"):
        parser.add_argument("--" + name, type=lambda text: Path(text).resolve(), required=True)
    parser.add_argument("--fixtures", type=lambda text: Path(text).resolve(), default=FIXTURES)
    args = parser.parse_args()
    if not args.java.is_file():
        raise FileNotFoundError(2, "Missing Java executable", str(args.java))
    check_fixtures(args.fixtures)
    releases = HERE / "releases.json"
    sources = {"jar": args.jar, "verifier": Path(__file__), "reference": HERE / "reference.py", "releases": releases}
    hashes = {key + "_sha256": sha(path) for key, path in sources.items()}
    profiles = json.loads(releases.read_bytes())
    if not profiles:
        raise ValueError("No REGENIE profiles listed in releases.json")
    args.out.mkdir(parents=True)
    results = []
    with tempfile.TemporaryDirectory(dir=args.out) as temp:
        masked = make_masked(args.fixtures, Path(temp))
        masked_hash = sha(masked.with_suffix(".bed"))
        for version in profiles:
            for case, kind, order, mac in CASES:
                try:
                    results.append(run_case(args, version, case, kind, order, mac, masked))
                except ValueError as exc:
                    raise ValueError(f"REGENIE {version} {case}: {exc}") from exc
    check_fixtures(args.fixtures)
    if any(sha(path) != hashes[key + "_sha256"] for key, path in sources.items()):
        raise ValueError("JAR, verifier, reference or release manifest changed during validation")
    total = sum(item["rows"] for item in results)
    report = dict(**hashes, masked_bed_sha256=masked_hash, results=results, total_rows=total)
    (args.out / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(f"Verified {total} ordered rows in {len(results)} quantitative comparisons.")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as failure:
        print(f"SKIP3. Missing {failure.filename}. Restore the inputs or generate controls with reference.py.",
              file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError, subprocess.TimeoutExpired) as failure:
        print(f"FAIL2. {failure}. Check inputs and rerun in a new directory.", file=sys.stderr)
        sys.exit(2)
