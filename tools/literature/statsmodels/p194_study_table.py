"""Read only the requested public results worksheet using the Python standard library."""
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile


def records(workbook, sheet_name):
    with ZipFile(workbook) as book:
        sheets = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
        sheet = next(s for s in sheets if s.get("name") == sheet_name)
        identifier = next(v for k, v in sheet.attrib.items() if k.endswith("}id"))
        links = ET.fromstring(book.read("xl/_rels/workbook.xml.rels"))
        target = next(link.get("Target") for link in links if link.get("Id") == identifier)
        path = target.lstrip("/") if target.startswith("/") else "xl/" + target
        strings = []
        if "xl/sharedStrings.xml" in book.namelist():
            for item in ET.fromstring(book.read("xl/sharedStrings.xml")):
                strings.append("".join(t.text or "" for t in item.findall(".//{*}t")))
        rows = ET.fromstring(book.read(path)).findall(".//{*}row")
        names = {}
        for row in rows:
            values = {}
            for cell in row.findall("{*}c"):
                column = re.match(r"[A-Z]+", cell.attrib["r"]).group()
                value = cell.find("{*}v")
                if cell.get("t") == "inlineStr":
                    values[column] = "".join(t.text or "" for t in cell.findall(".//{*}t"))
                elif value is not None:
                    values[column] = strings[int(value.text)] if cell.get("t") == "s" else value.text
            if not names:
                names = {column: label if list(values.values()).count(label) == 1 else f"{column}_{label}"
                         for column, label in values.items()}
            elif values:
                yield {label: values.get(column, "") for column, label in names.items()}
