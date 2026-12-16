# SPDX-License-Identifier: GPL-3.0-or-later
"""Run python3 table3.py to print the R039 public model selection audit. Reads in memory only."""
from urllib.request import urlopen
import hashlib
import io
import json
import re
import xml.etree.ElementTree as ET
import zipfile

SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12571882.1/41586_2025_9542_MOESM3_ESM.xlsx"
SHA256 = "91b5b4890a2727ae4de1aa158a61dae48e21b3f70da88c4fa9b86f417b8744c3"


def read_table():
    with urlopen(SOURCE, timeout=60) as response:
        blob = response.read()
    if hashlib.sha256(blob).hexdigest() != SHA256:
        raise ValueError("Supplement changed, check version before comparing")
    with zipfile.ZipFile(io.BytesIO(blob)) as archive:
        styles = ET.fromstring(archive.read("xl/styles.xml"))
        fonts = styles.find("{*}fonts")
        bold = {idx for idx, style in enumerate(styles.find("{*}cellXfs"))
                if fonts[int(style.get("fontId"))].find("{*}b") is not None}
        strings = ["".join(x.itertext()) for x in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
        workbook = ET.fromstring(archive.read("xl/workbook.xml"))
        if workbook.findall(".//{*}sheet")[3].get("name") != "ST3":
            raise ValueError("Unexpected workbook layout")
        sheet = ET.fromstring(archive.read("xl/worksheets/sheet4.xml"))
    cells = {}
    strong = set()
    for cell in sheet.iterfind(".//{*}c"):
        key = cell.get("r")
        value = cell.findtext("{*}v", "")
        if value:
            cells[key] = strings[int(value)] if cell.get("t") == "s" else value
            if int(cell.get("s", "0")) in bold:
                strong.add(key)
    return cells, strong


def compare():
    cells, strong = read_table()
    blocks, disagreements, threshold, excluded = 0, [], [], 0
    for first in (6, 31, 55):
        for row in range(first, first+20, 4):
            for cols in ("CDEF", "JKLM"):
                blocks += 1
                selected = [k for k, col in enumerate(cols, 1) if col+str(row) in strong]
                if len(selected) != 1:
                    raise ValueError(f"Ambiguous author choice at {cols}/{row}")
                scores = {}
                for k, col in enumerate(cols, 1):
                    proportions = list(map(float, cells[col+str(row+3)].split("/")))
                    if len(proportions) != k or any(x<0 or x>1 for x in proportions):
                        raise ValueError(f"Invalid class proportions at {col}{row+3}")
                    if min(proportions) < 0.05:
                        excluded += 1
                        continue
                    if min(proportions) == 0.05:
                        threshold.append(col+str(row+3))
                    scores[k] = float(cells[col+str(row)])
                pick = min(scores, key=scores.get)
                if pick != selected[0]:
                    disagreements.append(dict(row=row, columns=cols, lowest_eligible_bic=pick,
                                              author_selection=selected[0]))
    return dict(source=SOURCE, sha256=SHA256, comparisons=blocks, candidates=4*blocks,
                below_5_percent=excluded, rounded_to_5_percent=threshold,
                matches=blocks-len(disagreements), differences=disagreements,
                scope="Four models per block, using the reported rounded proportions. Excludes the additional fifth class at G59:G62.")


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2))
