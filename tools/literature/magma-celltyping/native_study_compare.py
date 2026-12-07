#!/usr/bin/env python3
"""Verify P035's combined results from separately adjusted values as printed in the workbook."""
import argparse
import csv
import hashlib
import json
from collections import Counter
from decimal import Decimal
from pathlib import Path
import subprocess


def checksum(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def table(path):
    with path.open(encoding="utf8") as stream:
        rows = list(csv.DictReader(stream,delimiter="\t"))
    keys = ["stage","dataset","region","cell_class","cell_type","factor"]
    result = {tuple(row[k] for k in keys):row for row in rows}
    if len(result) != len(rows):
        raise ValueError("Repeated study keys in " + str(path))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ["jar","study","work","report"]:
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    paths = {name:args.study/("STUDY-"+name+".tsv") for name in ["EWCE","MAGMA","PUBLISHED"]}
    subprocess.run(["java","-jar",str(args.jar),"magma-celltyping","combine-results","--magma",str(paths["MAGMA"]),
                    "--ewce",str(paths["EWCE"]),"--out",str(args.work)],check=True)
    m,e,reported = (table(paths[name]) for name in ["MAGMA","EWCE","PUBLISHED"])
    result_file = args.work/"combined.tsv"
    out = table(result_file)
    assert out.keys() == m.keys() == e.keys() == reported.keys() and len(out) == 210
    cutoff = Decimal("0.05")
    max_print, max_math, counts = {}, 0., Counter()
    for key, row in out.items():
        values = [Decimal(x[key]["fdr"]) for x in [m,e]]
        assert [Decimal(row[n]) for n in ["magma_fdr","ewce_fdr"]] == values
        expected = sum(values)/2
        observed = Decimal(reported[key]["average_fdr"])
        native = Decimal(row["average_fdr"])
        assert abs(native-expected) <= Decimal("2e-16")
        assert (expected < cutoff) == (observed < cutoff)
        max_math = max(max_math,float(abs(native-expected)))
        max_print[key[0]] = max(max_print.get(key[0],0.),float(abs(expected-observed)))
        counts[key[0]] += 1
        counts["magma_under_0.05"] += values[0] < cutoff
        counts["ewce_under_0.05"] += values[1] < cutoff
        counts["average_under_0.05"] += expected < cutoff
    assert counts["fetal"] == 75 and counts["adult"] == 135
    report = dict(status="PASS",jar_sha256=checksum(args.jar), rows=len(out), counts=dict(counts),
                  maximum_error_vs_decimal_arithmetic=max_math,maximum_difference_from_printed_mean=max_print,
                  classification_disagreements_at_0_05=0,reported_values="Published workbook cells are independently rounded.",
                  sources={name:checksum(file) for name,file in paths.items()},result_sha256=checksum(result_file))
    args.report.write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")


if __name__ == "__main__":
    main()
