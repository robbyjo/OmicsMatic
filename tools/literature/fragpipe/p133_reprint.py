"""Generate new Reprint tables for P133, using a named secondary source for the six conditions."""
import argparse
import csv
import json
from pathlib import Path
import re
import subprocess
from decimal import Decimal

from reprint_study import digest

EXPECTED_REPORT = "494c490166b3f0ef884a9214ea481f99f7a5d387b6dcb2e037ac6089ea93dfbe"
EXPECTED_SDRF = "728058755d8499c5a35d40a68b59434063cd43ee89c5a6647b57ad40f44ec61a"
RUNS = ["10", "11", "12", "7", "8", "9"]


def qualify(jar, report, sdrf, out, java):
    if digest(report.read_bytes()) != EXPECTED_REPORT or digest(sdrf.read_bytes()) != EXPECTED_SDRF:
        raise ValueError("Expected the pinned report and community SDRF for PXD066297")
    out.mkdir(exist_ok=False)
    with sdrf.open(encoding="utf8", newline="") as f:
        groups = {}
        for row in csv.DictReader(f, delimiter="\t"):
            name = re.fullmatch(r"P20230726-(\d{2})\.raw", row["comment[data file]"])
            if not name:
                raise ValueError("Unknown RAW file")
            key = str(int(name.group(1)))
            if key in groups:
                raise ValueError("Repeated sample")
            groups[key] = row["factor value[treatment]"]
    if set(groups) != set(RUNS):
        raise ValueError("Expected six experiment IDs")
    annotation = out / "experiment_annotation.tsv"
    annotation.write_bytes(("sample\tcondition\n" + "".join(k + "\t" + groups[k] + "\n" for k in RUNS)).encode())
    product = out / "reports"
    subprocess.run([java, "-jar", str(jar), "fragpipe", "reprint", "--input", str(report), "--annotation",
                    str(annotation), "--out", str(product)], check=True)
    with report.open(encoding="utf8", newline="") as f:
        groups_in_report = list(csv.DictReader(f, delimiter="\t"))
    results = {}
    for name, kind, suffix in [("reprint.spc.tsv", "Spectral Count", "_SPC"), ("reprint.int.tsv", "Intensity", "_INT")]:
        count = suffix == "_SPC"
        prefix = ["PROTID", "GENEID", "PROTLEN"] if count else ["PROTID", "GENEID"]
        rows = [prefix + [k + suffix for k in RUNS], ["na"] * len(prefix) + [groups[k] for k in RUNS]]
        for r in groups_in_report:
            values = [r[k + " " + kind] for k in RUNS]
            if not count and all(Decimal(v) == 0 for v in values):
                continue
            vals = [v if Decimal(v) != 0 else "0" for v in values]
            rows.append([r["Protein ID"], r["Gene"], *([r["Protein Length"]] if count else []), *vals])
        expected = ("\n".join("\t".join(row) for row in rows) + "\n").encode("utf8")
        if (product / name).read_bytes() != expected:
            raise ValueError("Independent P133 projection differed in " + name)
        results[name] = {"rows": len(rows)-2, "matched_numeric_cells": (len(rows)-2) * len(RUNS), "sha256": digest(expected)}
    return {"status": "PASS", "accession": "PXD066297", "source_sha256": EXPECTED_REPORT,
            "secondary_annotation_sha256": EXPECTED_SDRF, "conditions_by_experiment": groups, "reports": results,
            "jar_sha256": digest(jar.read_bytes()), "scope": "New reports from deposited combined protein measurements and community SDRF treatment labels."}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ["jar", "report", "sdrf", "new_directory"]:
        p.add_argument(arg, type=Path)
    p.add_argument("--java", default="java")
    a = p.parse_args()
    result = qualify(a.jar, a.report, a.sdrf, a.new_directory, a.java)
    (a.new_directory / "p133-reprint.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
