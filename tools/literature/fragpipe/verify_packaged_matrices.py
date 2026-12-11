"""Check every native matrix and its protein-group annotations against the PXD066297 release."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess

PROTEINS = "494c490166b3f0ef884a9214ea481f99f7a5d387b6dcb2e037ac6089ea93dfbe"
RUNS = ["10", "11", "12", "7", "8", "9"]
MEASURES = {
    "intensity": "Intensity",
    "maxlfq": "MaxLFQ Intensity",
    "spectral-count": "Spectral Count",
    "unique-spectral-count": "Unique Spectral Count",
    "total-spectral-count": "Total Spectral Count",
}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def qualify(java, jar, source, destination):
    if digest(source) != PROTEINS:
        raise ValueError("Expected the published PXD066297 combined_protein.tsv. See STUDY-REFERENCES.json")
    destination.mkdir(exist_ok=False)
    with source.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    if len(rows) != 3857:
        raise ValueError("Unexpected number of protein groups")
    group_header = ["input_row", "Protein", "Protein ID", "Gene", "Indistinguishable Proteins"]
    group_data = [[str(i), *(row[k] for k in group_header[1:])] for i, row in enumerate(rows, 1)]
    def as_bytes(header, values):
        return "".join("\t".join(fields) + "\n" for fields in [header, *values]).encode("utf-8")

    expected_groups = as_bytes(group_header, group_data)
    result = {"jar_sha256": digest(jar), "report_sha256": PROTEINS, "runs": RUNS, "protein_groups": len(rows),
              "group_annotation_sha256": hashlib.sha256(expected_groups).hexdigest(), "measures": {}}
    for name, suffix in MEASURES.items():
        product = destination / name
        args = [java, "-jar", str(jar), "fragpipe", "protein-matrix", "--input", str(source),
                "--measure", name, "--out", str(product)]
        subprocess.run(args, check=True)
        values = [[row["Protein"], *(row[run + " " + suffix] for run in RUNS)] for row in rows]
        data = as_bytes(["Protein", *RUNS], values)
        if (product / "matrix.tsv").read_bytes() != data or (product / "protein-groups.tsv").read_bytes() != expected_groups:
            raise ValueError("Report data or group annotations differ for " + name)
        status = json.loads((product / "analysis-status.json").read_bytes())
        if status != {"status": "completed", "exit_code": 0}:
            raise ValueError("Unexpected status for " + name)
        measure = {"matrix_sha256": hashlib.sha256(data).hexdigest(), "matched_cells": len(values) * len(RUNS)}
        if name.endswith("count"):
            for row, fields in zip(rows, values):
                if sum(map(int, fields[1:])) != int(row["Combined " + suffix]):
                    raise ValueError("Combined count differs for " + row["Protein"])
            delta = (product / "count-discrepancies.tsv").read_text(encoding="utf-8").splitlines()
            if delta != ["input_row\tProtein\tcombined_reported\tsample_sum\treason"]:
                raise ValueError("Expected zero count discrepancies")
            measure["matched_combined_counts"] = len(rows)
        result["measures"][name] = measure
    result["total_matched_cells"] = sum(v["matched_cells"] for v in result["measures"].values())
    result["total_matched_combined_counts"] = sum(v.get("matched_combined_counts", 0) for v in result["measures"].values())
    result["status"] = "PASS"
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jar", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument("new_directory", type=Path)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    result = qualify(args.java, args.jar.resolve(), args.report.resolve(), args.new_directory)
    (args.new_directory / "matrix-qualification.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
