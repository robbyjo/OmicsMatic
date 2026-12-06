"""Recover DeepRVAT's original sample-level aggregate SHAP arrays as data and check the published normalization."""
import argparse
import ast
import csv
import hashlib
import json
from math import fsum
from pathlib import Path
import pickletools
import re
import struct

ORIGINALS = {
    "shap_score_per_sampling.pkl": "e5bbcc0af3f44e60e92a6cd3cda40e037b710e41b8a70ec606288ee910029cb0",
    "shap_relative_per_sampling.pkl": "7cbd97c554421ccb6a6902e27e0291e2a453852829432502e0fc695e8b98db21",
}


def numerical_records(path, expected_sha):
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == expected_sha
    # Decode only the sample names and 34-element little-endian f8 payloads. No pickle opcode executes.
    names, values, tokens = [], [], []
    for opcode, value, _ in pickletools.genops(data):
        if opcode.name == "SHORT_BINUNICODE":
            tokens.append(value)
            if re.fullmatch(r"sample_\d+", value):
                names.append(value)
        elif opcode.name == "BINBYTES":
            assert len(value) == 34 * 8 and len(names) == 1 + len(values)
            values.append(struct.unpack("<34d", value))
    assert "f8" in tokens and "<" in tokens and len(names) == len(values) == 15
    assert set(names) == {f"sample_{i}" for i in range(1, 16)}
    return dict(zip(names, values))


def source_constants(path):
    definitions = {}
    for assignment in ast.parse(path.read_text()).body:
        if isinstance(assignment, ast.Assign) and isinstance(assignment.targets[0], ast.Name):
            key = assignment.targets[0].id
            if key in ("ANNOTATION_NAMES", "ANNOTATION_PRINT", "BINARY_ANNOTATION_CATEGORIES", "ANNOTATION_CODES"):
                definitions[key] = ast.literal_eval(assignment.value)
    return definitions


def study(refs, output):
    source = source_constants(refs / "P154-shap-utils.py")
    names = source["ANNOTATION_NAMES"]
    original, relative = [numerical_records(refs / ("P154-" + file), sha) for file, sha in ORIGINALS.items()]
    assert len(set(names)) == len(names) == 34
    maximum_difference = max(abs(x / max(arr) - y) for key, arr in original.items() for x,y in zip(arr, relative[key]))
    assert maximum_difference < 1e-12
    means = [fsum(values) / len(original) for values in zip(*original.values())]
    overall = [x / max(means) for x in means]
    output.mkdir(parents=True, exist_ok=True)
    with (output / "P154-splits.tsv").open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["split","feature","score","released_relative"])
        for key, row in original.items():
            writer.writerows((key, name, str(v), str(rel)) for name, v, rel in zip(names, row, relative[key]))
    quantitative = [i for i,n in enumerate(names) if n not in source["BINARY_ANNOTATION_CATEGORIES"]]
    # These are the actual key functions used in the authors' plotnine reorder operation.
    order = sorted(quantitative, key=lambda i: (source["ANNOTATION_CODES"][names[i]], source["ANNOTATION_PRINT"][names[i]]))
    result = dict(features=34, sampling_splits=15, source_raw_values=510, source_relative_values=510,
                  normalization_max_abs_error=maximum_difference, source_quantitative_bars=len(quantitative),
                  relative_bars=[dict(feature=names[i], display_name=source["ANNOTATION_PRINT"][names[i]],
                                      relative=overall[i], raw_mean=means[i]) for i in order],
                  split_relative_uses_each_split_max=True, aggregate_relative_uses_max_of_feature_means=True,
                  expression="Mean the 15 released importance values for each feature, divide by the greatest mean across all 34, then exclude binary features from the figure.")
    return result


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--refs", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    result = study(args.refs,args.out)
    (args.out / "aggregate.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps([r for r in result["relative_bars"] if r["feature"].startswith("DeepRipe")]))
