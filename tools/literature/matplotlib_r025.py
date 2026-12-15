"""Export the two Fig. 3f worksheets from the checksum-pinned R025 publisher workbook."""
import argparse
import csv
import hashlib
import re
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11578893.1/41586_2024_7944_MOESM7_ESM.xlsx"
SHA256 = "715a0f0b6dfff06c5aeb102b349a4a9ffc251327ad163608006de5b42e341903"


def sheets(path):
    with ZipFile(path) as zipfile:
        workbook = ET.fromstring(zipfile.read("xl/workbook.xml"))
        rels = {r.get("Id"): r.get("Target").lstrip("/")
                for r in ET.fromstring(zipfile.read("xl/_rels/workbook.xml.rels"))}
        strings = ["".join(s.itertext()) for s in ET.fromstring(zipfile.read("xl/sharedStrings.xml"))]
        for sheet in workbook.findall(".//{*}sheet"):
            name = sheet.get("name")
            if name not in ("3f_anova_cosine_sim", "3f_cytokine_matrix"):
                continue
            target = rels[sheet.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")]
            root = ET.fromstring(zipfile.read(target if target.startswith("xl/") else "xl/"+target))
            rows = []
            for row in root.findall(".//{*}row"):
                values = {}
                for cell in row.findall("{*}c"):
                    v = cell.findtext("{*}v")
                    if v is not None:
                        values[re.sub(r"\d", "", cell.get("r"))] = strings[int(v)] if cell.get("t") == "s" else v
                if values:
                    rows.append(values)
            yield name, rows


def export(workbook, directory):
    if hashlib.sha256(workbook.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Expected the unmodified Figure 3 source workbook from "+SOURCE)
    tabs = dict(sheets(workbook))
    stats = tabs["3f_anova_cosine_sim"]
    matrices = tabs["3f_cytokine_matrix"]
    summary_cols = list(stats[0])
    summary = [[r[c] for c in summary_cols] for r in stats]
    profiles = [["gene", "sample", "group", "bin", "expression"]]
    for group, start in (("fetal", 0), ("paediatric", 12)):
        for col, gene in matrices[start+1].items():
            for row in matrices[start+2:start+12]:
                profiles.append([gene, "published_aggregate", group, row["A"], row[col]])
    assert len(summary) == 66 and len(profiles) == 1301
    if not directory.parent.is_dir():
        directory.parent.mkdir(parents=True, exist_ok=True)
    directory.mkdir(exist_ok=False)
    for name, rows in (("summary.tsv", summary), ("aggregate-profiles.tsv", profiles)):
        with (directory/name).open("w", encoding="utf-8", newline="") as stream:
            csv.writer(stream, delimiter="\t", lineterminator="\n").writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    export(args.workbook, args.out)
