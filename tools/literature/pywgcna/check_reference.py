"""Compare independent direct PyWGCNA outputs against a completed OmicsMatic modules run."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.reader(stream, delimiter="\t"))


def identifiers(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t")
        fields = next(rows)
        return [r[0] for r in rows], fields[1:]


def number(text):
    return float("nan") if text in {"NA", "NaN", ""} else float(text)


def numeric_table(first, second, label):
    a, b = table(first), table(second)
    if a[0] != b[0] or len(a) != len(b):
        raise ValueError(f"{first.name} has different column order, labels or row count")
    count = nonfinite = 0
    large = 0.0
    for left, right in zip(a[1:], b[1:]):
        if len(left) != len(right) or len(left) != len(a[0]) or (label and left[0] != right[0]):
            raise ValueError(f"{first.name} row labels or lengths differ")
        for x, y in zip(left[int(label):], right[int(label):]):
            x, y = number(x), number(y)
            count += 1
            if not math.isfinite(x) or not math.isfinite(y):
                if (math.isnan(x) and math.isnan(y)) or x == y:
                    nonfinite += 1
                    continue
                raise ValueError(f"{first.name} has a nonfinite mismatch")
            large = max(large, abs(x-y))
            if not math.isclose(x, y, rel_tol=1e-10, abs_tol=1e-11):
                raise ValueError(f"{first.name} differs: {x} vs {y}")
    return {"compared": count, "matching_nonfinite": nonfinite, "max_absolute_difference": large}


def compare(source, direct, packaged):
    expression_samples, expression_genes = identifiers(source)
    model = json.loads((direct/"result.json").read_text())
    actual = json.loads((packaged/"runtime.json").read_text())
    if (model["input_sha256"] != hashlib.sha256(source.read_bytes()).hexdigest()
            or model["selected_power"] != actual["selected_power"] or model["version"] != actual["version"]):
        raise ValueError("Input checksum, selected power or source version differs")
    genes = table(direct/"modules.tsv")
    if genes != table(packaged/"modules.tsv"):
        raise ValueError("Exact gene IDs/order, dynamic colors, merged colors or numeric labels differ")
    eigen_samples = [row[0] for row in table(direct/"eigengenes.tsv")[1:]]
    retained_genes = {row[0] for row in genes[1:]}
    for axis, initial, selected in [("gene", expression_genes, retained_genes),
                                    ("sample", expression_samples, set(eigen_samples))]:
        expected = [[axis, "retained"]] + [[identifier, str(identifier in selected).lower()] for identifier in initial]
        if expected != table(packaged/(axis+"s.tsv")):
            raise ValueError(f"{axis} roster or inclusion flags differ")
    return {
        "direct": model, "absolute_tolerance": 1e-11, "relative_tolerance": 1e-10,
        "ordered_gene_assignments_equal": True, "ordered_input_rosters_and_inclusion_equal": True,
        "signed_unaltered_eigengenes": numeric_table(direct/"eigengenes.tsv", packaged/"eigengenes.tsv", True),
        "power_fit_statistics": numeric_table(direct/"soft-threshold.tsv", packaged/"soft-threshold.tsv", False),
        "source_power_thresholds_met": actual["power_met_thresholds"],
        "source_readout_sha256": {name: hashlib.sha256((direct/name).read_bytes()).hexdigest()
                                   for name in ["modules.tsv", "eigengenes.tsv", "soft-threshold.tsv"]},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["input", "direct", "packaged", "report"]:
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    receipt = compare(args.input, args.direct, args.packaged)
    with args.report.open("x", encoding="utf-8") as result:
        json.dump(receipt, result, indent=2, sort_keys=True, allow_nan=False)
        result.write("\n")
