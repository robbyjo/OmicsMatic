"""Reconstruct anonymous, source-observed spectral counts from P032 Supplementary Table 4."""
import argparse
import csv
import hashlib
import re
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

XLSX_SHA = "7bcea83727dca473a5acc61622c979881f249ff65c103c19e66d1a415060ab5c"
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
BAITS = {"R_MED12": "T1", "S_MED12": "T2"}


def source_rows(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != XLSX_SHA:
        raise ValueError("Use the unmodified journal Supplementary Table 4 workbook.")
    with ZipFile(path) as z:
        strings = ["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheet = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    rows = []
    for row in sheet.iter(NS + "row"):
        values = {}
        for c in row.iter(NS + "c"):
            col = re.match("[A-Z]+", c.get("r"))[0]
            value = c.findtext(NS + "v")
            if value is not None and c.get("t") == "s":
                value = strings[int(value)]
            if c.find(NS + "f") is not None:
                if c.findtext(NS + "f") != "-Inf" or value != "#NAME?":
                    raise ValueError("Unexpected source formula or cached result.")
                value = "-inf"
            values[col] = value
        if rows or values:
            rows.append(values)
    headers = rows[0]
    return [{label: r[col] for col, label in headers.items()} for r in rows[1:]]


def write_table(path, rows):
    with path.open("x", newline="") as stream:
        csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)


def counts(values):
    result = [int(s) for s in values.split("|")]
    if len(result) != 3 or min(result) < 0:
        raise ValueError("Expected three nonnegative integer counts.")
    return result


def prepare(workbook, dest):
    original = source_rows(workbook)
    assert len(original) == 1789 and len({(r["Bait"], r["Prey"]) for r in original}) == len(original)
    assert Counter(r["Bait"] for r in original) == {"R_MED12": 859, "S_MED12": 930}
    ids = {}
    for row in original:
        # Index aliases preserve cross-condition identity but publish no ranked proteins.
        ids.setdefault(row["Prey"], f"P{len(ids) + 1:05d}")
        assert int(row["SpecSum"]) == sum(counts(row["Spec"]))
        assert int(row["NumReplicates"]) == 3
        assert row["control"] == {"R_MED12": "IgG_R", "S_MED12": "IgG_S"}[row["Bait"]]
    dest.mkdir()
    output_cols = list(original[0])[:17]
    output = [output_cols]
    for r in original:
        d = dict(r, Bait=BAITS[r["Bait"]], Prey=ids[r["Prey"]], PreyGene=ids[r["Prey"]])
        output.append([d[k] for k in output_cols])
    write_table(dest / "published.tsv", output)
    for name, keep in [("T1", ["T1"]), ("T2", ["T2"]), ("pooled", ["T1","T2"])]:
        records = [r for r in original if BAITS[r["Bait"]] in keep]
        ordered = sorted({ids[r["Prey"]] for r in records})
        runs = [(f"{group}{role}{n}", group if role == "T" else group+"C", role)
                for group in keep for role in ["T","C"] for n in (1,2,3)]
        d = dest / name
        d.mkdir()
        seen = {protein:{} for protein in ordered}
        for r in records:
            group, protein = BAITS[r["Bait"]], ids[r["Prey"]]
            for role, key in [("T","Spec"),("C","ctrlCounts")]:
                for i,count in enumerate(counts(r[key]),1):
                    seen[protein][f"{group}{role}{i}"] = count
        write_table(d / "design.tsv", [("run","bait","role"), *runs])
        write_table(d / "preys.tsv", [("prey","length","gene"), *((p,1,p) for p in ordered)])
        write_table(d / "counts.tsv", [("prey", *(r[0] for r in runs)),
                    *((p, *(seen[p].get(r[0], ".") for r in runs)) for p in ordered)])
        write_table(d / "prey.txt", [(p,1,p) for p in ordered])
        write_table(d / "bait.txt", runs)
        for zeros in ["keep","omit"]:
            pairs = [(run,bait,p,seen[p][run]) for run,bait,_ in runs for p in ordered
                     if run in seen[p] and (zeros == "keep" or seen[p][run] != 0)]
            write_table(d / ("interactions-"+zeros+".txt"), pairs)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--workbook", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    prepare(args.workbook, args.out)
