# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare both native iBAQ paths with base R on the original P230 workbook."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

import openpyxl


BOOK = "cde68e462fdc9e2ee81917f55320f1c15d2c6411df3501d28ead1bfae1f38d65"
GROUPS = ["WT", "A110T", "L266S", "G267S", "R359C"]
KEYS = {"KDM1A", "NCOR1", "NCOR2"}


def require(ok, label):
    if not ok:
        raise ValueError("Failed check for " + label)


def sha(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def extract(book, values, design):
    require(sha(book) == BOOK, "P230 mmc2.xlsx SHA-256")
    wb = openpyxl.load_workbook(book, read_only=True, data_only=True)
    keys = {}
    try:
        sheet = wb["Table S3"]
        source = iter(sheet.values)
        require(next(source)[0].startswith("Table S4."), "caption")
        header = next(source)
        names = [f"{g}_{i}" for g in GROUPS for i in range(1, 4)]
        require(header[0] == "Protein IDs" and header[3] == "Gene names"
                and list(header[4:]) == names, "sample order")
        with design.open("x", encoding="utf-8", newline="") as f:
            out = csv.writer(f, delimiter="\t")
            out.writerow(["sample", "group"])
            for name in names:
                out.writerow([name, name.rsplit("_", 1)[0]])
        with values.open("x", encoding="utf-8", newline="") as f:
            out = csv.writer(f, delimiter="\t")
            out.writerow([header[0], *names])
            for record in source:
                out.writerow([record[0], *record[4:]])
                if record[3] in KEYS:
                    require(record[3] not in keys.values(), "unique figure label")
                    keys[record[0]] = record[3]
    finally:
        wb.close()
    require(set(keys.values()) == KEYS and len(rows(values)) == 472, "protein groups")
    return keys


def compare(reference, actual, nrows, exact):
    expected, found = rows(reference), rows(actual)
    require(len(expected) == len(found) == nrows, actual.name)
    require(list(expected[0]) == list(found[0]), actual.name + " columns")
    largest = 0.0
    numeric = undefined = 0
    for i, (a, b) in enumerate(zip(expected, found), 2):
        for j, key in enumerate(a):
            label = f"{actual.name} row {i} {key}"
            if j < exact or a[key] == "NA":
                require(a[key] == b[key], label)
                undefined += a[key] == "NA"
            else:
                x, y = float(a[key]), float(b[key])
                err = abs(x-y) / max(1, abs(x))
                require(math.isfinite(err) and err <= 1e-11, label)
                numeric += 1
                largest = max(largest, err)
    return dict(rows=nrows, numeric=numeric, undefined=undefined, max_scaled_error=largest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["java", "jar", "workbook", "rscript", "out"]:
        parser.add_argument("--"+key, required=True, type=Path)
    args = parser.parse_args()
    work = args.out
    work.mkdir(parents=True, exist_ok=False)
    values, design = work/"extracted.tsv", work/"design.tsv"
    keys = extract(args.workbook, values, design)
    summary, pre = work/"filtered.tsv", work/"input.tsv"
    subprocess.run([args.rscript, "--vanilla", Path(__file__).with_name("reference.R"),
                    values, design, summary, pre], check=True)
    for mode, params in [("p230", ["--input", args.workbook]),
                         ("ibaq", ["--input", values, "--design", design, "--reference", "WT"])]:
        subprocess.run([args.java, "-jar", args.jar, "protein-groups", mode, *params,
                        "--out", work/mode, "--no-config", "--no-log"], check=True)
    files = {}
    for name in ["group-input", "group-summary", "imputed", "matrix", "excluded", "quantiles", "contrasts"]:
        file = name+".tsv"
        files[file] = sha(work/"p230"/file)
        require(files[file] == sha(work/"ibaq"/file), file + " workbook vs table")
    folder = work/"p230"
    report = dict(workbook_sha256=BOOK, identical_tables=files)
    report["all"] = compare(pre, folder/"group-input.tsv", 2360, 7)
    report["retained"] = compare(summary, folder/"group-summary.tsv", 840, 6)
    before, after = rows(folder/"group-input.tsv"), rows(folder/"group-summary.tsv")
    report["input_counts"] = {key: sum(int(r[key]) for r in before)
                              for key in ["positive", "zero", "absent"]}
    report["imputed"] = sum(int(r["imputed"]) for r in after)
    report["with_fills"] = sum(int(r["imputed"]) > 0 for r in after)
    report["unresolved"] = sum(int(r["unresolved"]) for r in after)
    report["contrasts"] = len(rows(folder/"contrasts.tsv"))
    require(report["imputed"] == 95 and report["unresolved"] == 0
            and report["contrasts"] == 672, "MinDet and tests")
    figure = {}
    for pid, gene in keys.items():
        subset = [r for r in before if r["protein_id"] == pid]
        require([r["group"] for r in subset] == GROUPS, gene)
        retained = gene != "KDM1A"
        require(all(int(r["eligible"]) == int(retained) for r in subset), gene+" eligibility")
        require(sum(r["protein_id"] == pid for r in after) == (5 if retained else 0), gene+" filter")
        figure[gene] = subset
    require([int(r["positive"]) for r in figure["KDM1A"]] == [3, 1, 0, 0, 3], "KDM1A")
    warnings = (folder/"WARNINGS.md").read_text(encoding="utf-8")
    require("KDM1A" in warnings and "MaxQuant" in warnings, "study warnings")
    report["figure_groups"] = figure
    require(sha(args.workbook) == BOOK, "unchanged workbook")
    (work/"comparison.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print("PASS", report["all"], report["retained"], report["input_counts"])


if __name__ == "__main__":
    main()
