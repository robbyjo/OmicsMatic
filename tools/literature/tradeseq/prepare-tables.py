"""Export the exact published P008 tradeSeq statistics, preserving missing cells and gene labels."""
import csv
import hashlib
import io
from pathlib import Path
import re
import xml.etree.ElementTree as ET
import zipfile

source=Path("p008-supp.zip")
out=Path("paper-tables")
out.mkdir()
with zipfile.ZipFile(source) as archive:
    for number in (5,7,8):
        member,=[n for n in archive.namelist() if not n.startswith("__") and n.endswith(f"SupplementaryTable{number}_revision.xlsx")]
        with zipfile.ZipFile(io.BytesIO(archive.read(member))) as book:
            strings=["".join(e.itertext()) for e in ET.fromstring(book.read("xl/sharedStrings.xml"))]
            sheets=ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
            for i,sheet in enumerate(sheets,1):
                name=f"table{number}-{i}.tsv"
                rows=ET.fromstring(book.read(f"xl/worksheets/sheet{i}.xml")).findall(".//{*}row")
                with (out/name).open("w",newline="",encoding="utf-8") as f:
                    writer=csv.writer(f,delimiter="\t",lineterminator="\n")
                    keys=None
                    for row in rows:
                        cells={}
                        for c in row.findall("{*}c"):
                            value=c.findtext("{*}v")
                            if value is not None:
                                col=re.match("[A-Z]+",c.attrib["r"])[0]
                                cells[col]=strings[int(value)] if c.get("t")=="s" else value
                        if not cells.get("A"): continue
                        if keys is None:
                            keys=list(cells)
                            writer.writerow([cells[k].split(" (")[0].strip() for k in keys])
                        else: writer.writerow([cells.get(k,"NA") for k in keys])
                print(name,sheet.attrib["name"],hashlib.sha256((out/name).read_bytes()).hexdigest())
