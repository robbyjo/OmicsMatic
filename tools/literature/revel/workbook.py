"""Read the two SHA-256-pinned PMC workbooks using only the standard library."""
from xml.etree import ElementTree as ET
import re
from zipfile import ZipFile

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def sheet(workbook, index):
    """Yield nonempty cells by column letter in the original worksheet order."""
    with ZipFile(workbook) as book:
        shared = []
        if "xl/sharedStrings.xml" in book.namelist():
            table = ET.fromstring(book.read("xl/sharedStrings.xml"))
            shared = ["".join(t.text or "" for t in s.iter(NS + "t")) for s in table]
        with book.open(f"xl/worksheets/sheet{index}.xml") as source:
            for _, row in ET.iterparse(source, events=("end",)):
                if row.tag != NS + "row":
                    continue
                cells = {}
                for cell in row.iter(NS + "c"):
                    key = re.fullmatch(r"([A-Z]+)[0-9]+", cell.attrib["r"])[1]
                    raw = cell.findtext(NS + "v")
                    if cell.get("t") == "inlineStr":
                        raw = "".join(t.text or "" for t in cell.iter(NS + "t"))
                    elif raw and cell.get("t") == "s":
                        raw = shared[int(raw)]
                    if raw:
                        cells[key] = raw
                row.clear()
                yield cells
