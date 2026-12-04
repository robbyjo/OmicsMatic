"""Read the authors' supplementary tables and prepare the DCM lookup without inferring alleles."""
import argparse
import csv
import json
import re
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter
from pathlib import Path

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def sheet(path, number, header):
    with zipfile.ZipFile(path) as book:
        strings = ["".join(node.itertext()) for node in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        root = ET.fromstring(book.read("xl/worksheets/sheet%d.xml" % number))
    rows = []
    columns = {}
    for element in root.iter(NS + "row"):
        index = int(element.get("r"))
        fields = {}
        for cell in element.findall(NS + "c"):
            value = cell.findtext(NS + "v")
            if value is not None:
                col = re.match(r"[A-Z]+", cell.get("r"))[0]
                fields[col] = strings[int(value)] if cell.get("t") == "s" else value
        if index == header:
            columns = fields
        elif index > header and fields:
            rows.append({columns[k]: v for k, v in fields.items() if k in columns})
    return rows


def main(directory):
    dcm = sheet(directory / "p090.xlsx", 7, 2)
    unique = {}
    keys = ["CHR", "BP", "SNP", "A1", "A2"]
    for row in dcm:
        key = tuple(row[k] for k in keys)
        unique[key] = dict(zip(keys, key))
    with (directory / "p090-variants.tsv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=keys, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(unique.values())
    crc = sheet(directory / "p169.xlsx", 3, 9)
    annotations = sheet(directory / "p169.xlsx", 2, 3)
    assert all(r.get("Annotation") and r.get("Reference") for r in annotations)
    valid = [row for row in crc if row.get("rsid") and row.get("GWAS_topSNP")]
    pips = [r for r in valid if re.fullmatch(r"[0-9.Ee+-]+", r.get("PIP", ""))]
    assigned = [r for r in pips if re.fullmatch(r"[1-9][0-9]*", r.get("set number", ""))]
    sets = {(r["GWAS_topSNP"], r["set number"]) for r in assigned}
    counts = {"P090": {"table_rows": len(dcm), "unique_variant_keys": len(unique),
                      "analyses": dict(Counter(r["Study"] for r in dcm)),
                      "locus_study_sets": len({(r["Joint Locus"], r["Study"], r["CREDIBLE_SET"]) for r in dcm})},
              "P169": {"annotation_rows": len(annotations), "annotated_variant_rows": len(valid),
                      "numeric_pip_rows": len(pips), "assigned_variant_rows": len(assigned),
                      "distinct_lead_set_pairs": len(sets),
                      "assigned_pip_at_or_below_0_001": sum(float(r["PIP"]) <= 0.001 for r in assigned)}}
    (directory / "paper-tables.json").write_text(json.dumps(counts, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    main(parser.parse_args().directory)
