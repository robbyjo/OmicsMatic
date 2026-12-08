"""Extract the source-labelled 300-gene Vizgen panel from P009 Supplementary Table 1."""
import argparse
import io
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile


def panel(archive):
    ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with ZipFile(archive) as tables:
        name, = [n for n in tables.namelist() if n.endswith("TableS1_MERFISHGenePanel.xlsx")]
        workbook = tables.read(name)
    with ZipFile(io.BytesIO(workbook)) as xlsx:
        strings = ["".join(z.itertext()) for z in ET.fromstring(xlsx.read("xl/sharedStrings.xml"))]
        rows = []
        for row in ET.fromstring(xlsx.read("xl/worksheets/sheet1.xml")).findall(".//s:sheetData/s:row", ns):
            values = {}
            for cell in row.findall("s:c", ns):
                val = cell.findtext("s:v", default="", namespaces=ns)
                col = re.fullmatch(r"([A-Z]+)[0-9]+", cell.attrib["r"]).group(1)
                values[col] = strings[int(val)] if cell.get("t") == "s" and val else val
            rows.append(values)
    header = next(i for i, row in enumerate(rows) if "Vizgen Gene" in row.values())
    col, = [col for col, val in rows[header].items() if val == "Vizgen Gene"]
    genes = [row[col].strip() for row in rows[header+1:] if row.get(col, "").strip()]
    assert len(genes) == len(set(genes)) == 300
    return genes


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    with args.out.open("x", encoding="utf-8") as dest:
        dest.write("\n".join(panel(args.archive)) + "\n")
