# SPDX-License-Identifier: GPL-3.0-or-later
"""R046 reference calculation with either reported pandas version. Compare all rows."""
import argparse
import hashlib
import json
import subprocess
import tempfile
from pathlib import Path

import h5py
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
REFERENCE = ROOT / "docs/literature/matplotlib/R046-sample-counts.json"
LEVELS = ("level_1_annot", "level_2_annot")


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1024 * 1024), b""):
            h.update(b)
    return h.hexdigest()


def metadata(path, reference):
    columns = {}
    with h5py.File(path, "r") as h:
        for key, spec in reference["columns"].items():
            g = h["obs"][key]
            labels = g["categories"].asstr()[:].tolist()
            codes = g["codes"][:]
            if (str(codes.dtype) != spec["codes_dtype"] or hashlib.sha256(codes.tobytes()).hexdigest()
                    != spec["codes_sha256"] or hashlib.sha256(json.dumps(labels, ensure_ascii=False).encode()).hexdigest()
                    != spec["categories_sha256"]):
                raise ValueError("Unexpected input for observation column " + key)
            columns[key] = pd.Categorical.from_codes(codes, labels)
    return pd.DataFrame(columns)


def expected(frame, reference, minimum, min_samples):
    summaries = []
    details = []
    subset = frame.loc[~frame.age_unified.isin(reference["excluded_age_categories"])]
    if len(frame) != 1077238 or len(subset) != 734102 or subset.age_unified.isna().sum() != 43799:
        raise ValueError("The verified public cohort changed")
    for level in LEVELS:
        samples = frame.sampleID.cat.categories
        labels = frame[level].cat.categories
        # Keep unused categories. The first age is computed at two different grouping levels.
        grid = pd.MultiIndex.from_product([labels, samples], names=[level, "sampleID"])
        counts = {}
        ages = {}
        for panel, obs in [("all", frame), ("postnatal", subset)]:
            grouped = obs.groupby([level, "sampleID"], observed=True)
            counts[panel] = grouped.size().reindex(grid, fill_value=0)
            ages[panel] = grouped.age_unified.first().reindex(grid)
            first = obs.groupby("sampleID", observed=True).age_unified.first()
            for label in labels:
                totals = counts[panel].loc[label]
                eligible = totals[totals >= minimum].index
                age_known = ages[panel].loc[label].loc[eligible].dropna().index
                distinct = first.reindex(age_known).nunique(dropna=True)
                if minimum == 10 and len(eligible) != reference["samples"][level + "_" + panel][label]:
                    raise ValueError("Reference sample totals differ for " + label)
                summaries.append(dict(level=level, cell_type=label, panel=panel, cells=int(totals.sum()),
                                      samples=len(eligible), samples_with_age=len(age_known), unique_ages=distinct,
                                      insufficient_cells=int(totals.sum()) < 50,
                                      insufficient_samples=len(eligible) < min_samples))
        # The CLI emits the two panel summaries adjacent within each HDF5 label.
        by_panel = summaries[-2 * len(labels):]
        summaries[-2 * len(labels):] = [row for pair in zip(by_panel[:len(labels)], by_panel[len(labels):])
                                         for row in pair]
        for i, (label, sample) in enumerate(grid):
            record = dict(level=level, cell_type=label, sampleID=sample)
            for panel in counts:
                record[panel + "_cells"] = counts[panel].iat[i]
                age = ages[panel].iat[i]
                record[panel + "_age"] = "NA" if pd.isna(age) else str(age)
                record[panel + "_pass"] = counts[panel].iat[i] >= minimum
            details.append(record)
    return pd.DataFrame(summaries), pd.DataFrame(details)


def compare(path, table):
    observed = pd.read_csv(path, sep="\t", keep_default_na=False, dtype=str, quoting=3)
    if sorted(observed) != sorted(table) or len(observed) != len(table):
        raise ValueError("Unexpected fields or record count in " + path.name)
    for name, values in table.items():
        formatted = values.astype(str)
        if values.dtype.kind == "b":
            formatted = formatted.str.lower()
        failures = observed[name] != formatted
        if failures.any():
            i = failures.idxmax()
            raise ValueError(f"{path.name} row {i+2}, {name}: expected {formatted[i]}, got {observed[name][i]}")
    return dict(rows=len(observed), fields=len(observed.columns), sha256=sha(path))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--atlas", type=Path, required=True)
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if pd.__version__ not in ("1.3.0", "1.3.5"):
        parser.error("Use pandas 1.3.0 or 1.3.5 for the R046 comparison")
    if args.out.exists():
        parser.error("Choose a new output folder")
    reference = json.loads(REFERENCE.read_text(encoding="utf8"))
    frame = metadata(args.atlas, reference)
    record = dict(pandas=pd.__version__, input_sha256=sha(args.atlas), jar_sha256=sha(args.jar),
                  verifier_sha256=sha(Path(__file__)), source_columns=reference["columns"],
                  study="R046", source=reference["url"], etag=reference["etag"], checks=[])
    for minimum, samples in [(10, 2), (15, 3)]:
        summary, details = expected(frame, reference, minimum, samples)
        with tempfile.TemporaryDirectory() as temp:
            out = Path(temp) / "counts"
            command = [args.java, "-jar", str(args.jar), "pandas-tables", "atlas", "--atlas", str(args.atlas),
                       "--out", str(out), "--no-log", "--no-config"]
            if minimum != 10:
                command += ["--min-cells", str(minimum), "--min-samples", str(samples)]
            subprocess.run(command, check=True, timeout=300)
            result = dict(minimum_cells=minimum, minimum_samples=samples,
                          flagged=int((summary.insufficient_cells | summary.insufficient_samples).sum()),
                          summary=compare(out / "summary.tsv", summary),
                          details=compare(out / "sample-counts.tsv", details))
            record["checks"].append(result)
    if record["jar_sha256"] != sha(args.jar) or record["input_sha256"] != sha(args.atlas):
        raise IOError("Input or package changed during verification")
    record["status"] = "PASS"
    args.out.mkdir()
    (args.out / "summary.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf8")
    print("Verified", len(details), "sample rows and", len(summary), "summaries at both thresholds")


if __name__ == "__main__":
    main()
