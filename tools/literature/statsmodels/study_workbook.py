from xml.etree import ElementTree as ET
from zipfile import ZipFile
import re

def read_sheet(path, sheet):
    """Read nonempty cells by Excel column from one ordinary or shared-string worksheet."""
    ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with ZipFile(path) as workbook:
        book = ET.fromstring(workbook.read("xl/workbook.xml"))
        sheet_node = next(e for e in book.findall(".//s:sheet", ns) if e.get("name") == sheet)
        rid = next(val for key, val in sheet_node.attrib.items() if key.endswith("}id"))
        relationships = ET.fromstring(workbook.read("xl/_rels/workbook.xml.rels"))
        target = next(e.get("Target") for e in relationships if e.get("Id") == rid).lstrip("/")
        target = target if target.startswith("xl/") else "xl/" + target
        words = []
        if "xl/sharedStrings.xml" in workbook.namelist():
            table = ET.fromstring(workbook.read("xl/sharedStrings.xml"))
            words = ["".join(t.text or "" for t in cell.findall(".//s:t", ns)) for cell in table]
        rows = {}
        for row in ET.fromstring(workbook.read(target)).findall(".//s:row", ns):
            values = {}
            for cell in row.findall("s:c", ns):
                col = re.match("[A-Z]+", cell.attrib["r"])[0]
                value = cell.findtext("s:v", "", ns)
                if cell.get("t") == "s" and value:
                    value = words[int(value)]
                elif cell.get("t") == "inlineStr":
                    value = "".join(t.text or "" for t in cell.findall(".//s:t", ns))
                if value.strip():
                    values[col] = value.strip()
            if values:
                rows[int(row.get("r"))] = values
        return rows

import csv
import json


def write_table(path, fields, rows):
    with path.open("x", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_table(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_json(path, obj):
    with path.open("x", encoding="utf-8") as handle:
        json.dump(obj, handle, indent=2, sort_keys=True, allow_nan=False)
        handle.write("\n")
