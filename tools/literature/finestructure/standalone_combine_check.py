"""Compare unmodified ChromoCombine, OmicsMatic's adapter, and native regional calibration on actual paintings."""
import argparse
from decimal import Decimal, localcontext
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

MATRICES = ("chunkcounts", "chunklengths", "mutationprobs", "regionchunkcounts", "regionsquaredchunkcounts")


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def filename(prefix, kind):
    return Path(str(prefix) + "." + kind + ".out")


def matrix(path):
    with path.open(encoding="utf-8") as stream:
        line = next(stream)
        factor = None
        if line.startswith("#Cfactor"):
            factor = Decimal(line.split()[1])
            line = next(stream)
        columns = line.split()[1:]
        rows = {}
        for line in stream:
            if not line.strip():
                continue
            key, *values = line.split()
            if key in rows or len(values) != len(columns):
                raise ValueError("Duplicate row or ragged matrix " + str(path))
            rows[key] = list(map(Decimal, values))
    return factor, columns, rows


def pooled(roots, kind):
    columns = None
    total = {}
    for prefix in roots:
        _, names, rows = matrix(filename(prefix, kind))
        if columns is not None and columns != names:
            raise ValueError("Mismatched donor columns")
        columns = names
        for row, values in rows.items():
            previous = total.get(row, [Decimal(0)] * len(names))
            total[row] = [x + y for x, y in zip(previous, values, strict=True)]
    return columns, total


def independent_factor(roots):
    columns, sums = pooled(roots, "regionchunkcounts")
    square_columns, squares = pooled(roots, "regionsquaredchunkcounts")
    assert columns == square_columns and list(sums.keys()) == list(squares.keys())
    donors = columns[1:]
    variance = {}
    for recipient, values in sums.items():
        regions, *moment = values
        mass = sum(moment)
        assert squares[recipient][0] == regions
        for j, (donor, s) in enumerate(zip(donors, moment, strict=True)):
            empirical = (squares[recipient][j+1] - s**2 / regions) / (regions-1) if regions > 1 else 0
            expected = (s / regions) * (1 - s / mass) if regions > 1 and mass > 0 else 0
            variance[recipient, donor] = (empirical, expected)
    ratios = []
    symmetric = len(donors) == len(sums)
    if symmetric:
        assert set(sums) == set(donors)
    for (i, j), (observed, expected) in variance.items():
        if symmetric:
            other_observed, other_expected = variance[j, i]
            observed += other_observed
            expected += other_expected
        if expected > Decimal("1e-5"):
            ratios.append(2 * observed / expected)
    return sum(ratios) / len(ratios), len(ratios)


def agrees(expected, actual):
    return abs(expected - actual) <= abs(expected) * Decimal("5e-9")


def check(args, work):
    roots = [Path(root).resolve() for root in args.roots]
    listing = work / "paintings.txt"
    listing.write_text("".join(str(p)+"\n" for p in roots))
    direct = work / "direct"
    subprocess.run([args.original, "-o", direct, *roots], check=True, capture_output=True)
    def run(operation, dest, extras):
        subprocess.run(["java", "-jar", args.jar, "finestructure", operation, "--paintings", listing,
                        *extras, "--out", work / dest], check=True, stdout=subprocess.DEVNULL)
    run("combine-original", "packaged", ["--release","chromocombine-0.0.4","--runtime-dir",args.original.parent])
    run("calibration-factor", "native", [])
    native = json.loads((work / "native/summary.json").read_text())
    assert "penultimate" in (work / "packaged/WARNINGS.md").read_text()
    calculated, terms = independent_factor(roots)
    cfactor = matrix(filename(direct, "chunkcounts"))[0]
    assert calculated > 0 and agrees(calculated, cfactor) and terms == native["eligible_cells"]
    error = abs(Decimal(str(native["c_factor"])) - calculated)
    assert error <= abs(calculated)*Decimal("1e-12")
    tables = {}
    for kind in MATRICES:
        actual = filename(direct, kind)
        assert digest(actual) == digest(filename(work / "packaged/combined", kind))
        _, columns, rows = matrix(actual)
        expected_columns, sums = pooled(roots, kind)
        assert columns == expected_columns and set(rows) == set(sums)
        regional = kind in ("regionchunkcounts","regionsquaredchunkcounts")
        differences = 0
        for row, raw_values in sums.items():
            for col, (written, expected) in enumerate(zip(rows[row], raw_values, strict=True)):
                addressed = raw_values[-2] if regional and col == len(columns)-1 else expected
                if not agrees(addressed, written):
                    raise ValueError("Unexpected original output discrepancy in " + kind + ", column " + str(col))
                differences += int(not agrees(expected, written))
        tables[kind] = {"rows":len(rows),"numeric_columns":len(columns),"numeric_cells":len(rows)*len(columns),
                        "raw_sum_disagreements_at_source_print_precision":differences,
                        "direct_and_packaged_sha256":digest(actual)}
    return {"status":"PASS","data":args.label,"jar_sha256":digest(args.jar),"original_sha256":digest(args.original),
            "painting_prefixes":len(roots),"c_factor_original_printed":str(cfactor),
            "c_factor_independent_decimal":str(calculated),"c_factor_native_java":native["c_factor"],
            "native_absolute_difference":float(error),"eligible_cells":terms,"symmetrized":native["symmetrized"],
            "tables":tables, "input_sha256_by_painting":[{k:digest(filename(p, k)) for k in MATRICES} for p in roots]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar",type=Path,required=True)
    parser.add_argument("--original",type=Path,required=True)
    parser.add_argument("--label",required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("roots",nargs="+")
    args = parser.parse_args()
    with localcontext() as context, tempfile.TemporaryDirectory(dir=args.out.parent, prefix="combine-check-") as directory:
        context.prec = 50
        receipt = check(args,Path(directory))
    with args.out.open("x", encoding="utf-8") as output:
        json.dump(receipt,output,indent=2,allow_nan=False)
        output.write("\n")
