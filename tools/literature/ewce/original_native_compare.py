"""Compare ordinary R-seeded sampling and an exact R draw replay with the human AIBS EWCE reference."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_by_key(path, key):
    with path.open(encoding="utf-8", newline="") as stream:
        records = csv.DictReader(stream, delimiter="\t")
        if key not in records.fieldnames:
            raise ValueError(f"{path} has no {key} field")
        result = {}
        for row in records:
            label = row.pop(key)
            if label in result:
                raise ValueError(f"Duplicate {key} in {path}")
            result[label] = row
    return result


def differences(original, computed):
    if original.keys() != computed.keys():
        raise ValueError("Observed identifiers differ")
    maxima = {}
    total = 0
    for label, source in original.items():
        if source.keys() != computed[label].keys():
            raise ValueError(f"Output fields differ for {label}")
        for col, value in source.items():
            difference = abs(float(value) - float(computed[label][col]))
            if not math.isfinite(difference):
                raise ValueError(f"Nonfinite comparison for {label} {col}")
            maxima[col] = max(maxima.get(col, 0.0), difference)
            total += 1
    return {"max_absolute_difference_by_field": maxima, "fields_compared": total}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jar", required=True, type=Path)
    ap.add_argument("--inputs", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    a = ap.parse_args()
    jar = a.jar.resolve(strict=True)
    refs = a.inputs.resolve(strict=True)
    a.out.mkdir(exist_ok=False, parents=True)
    baseline = read_by_key(refs / "original-results.tsv", "CellType")
    nulls = read_by_key(refs / "original-bootstrap-sums.tsv", "replicate")
    stop = 1e-12
    receipt = {"status": "PASS", "reference": "EWCE 1.16.0 human AIBS; source seed 1234",
               "threshold_absolute": stop, "jar_sha256": digest(jar),
               "input_sha256": {p.name: digest(p) for p in sorted(refs.iterdir()) if p.is_file()}, "runs": {}}
    for method in ("seeded", "replay"):
        out = (a.out / method).absolute()
        options = ["--specificity", str(refs / "specificity.tsv.gz"), "--hits", str(refs / "hits.txt"),
                   "--background", str(refs / "background.txt"), "--level", "1", "--reps", "100",
                   "--bootstrap-sums", "true", "--out", str(out)]
        options += ["--seed", "1234"] if method == "seeded" else ["--draws", str(refs / "draws.tsv")]
        command = ["java", "-jar", str(jar), "ewce", "enrich"] + options
        with (a.out / (method + ".log")).open("wb") as log:
            subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
        result = differences(baseline, read_by_key(out / "results.tsv", "CellType"))
        boot = differences(nulls, read_by_key(out / "bootstrap-sums.tsv", "replicate"))
        peak = max([*result["max_absolute_difference_by_field"].values(),
                    *boot["max_absolute_difference_by_field"].values()])
        if peak > stop:
            receipt["status"] = "FAIL"
        receipt["runs"][method] = {"status": "PASS" if peak <= stop else "FAIL", "source_seed": 1234,
                                   "original_cells": len(baseline), "original_reps": len(nulls),
                                   "statistics": result, "bootstrap_sums": boot,
                                   "cli_status": json.loads((out / "analysis-status.json").read_bytes()),
                                   "output_sha256": {n: digest(out / n) for n in
                                                     ("results.tsv","sums.tsv","bootstrap-sums.tsv","hit-membership.tsv")}}
    with (a.out / "comparison.json").open("x", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2, allow_nan=False)
        f.write("\n")
    if receipt["status"] != "PASS":
        raise SystemExit(1)


if __name__ == "__main__":
    main()
