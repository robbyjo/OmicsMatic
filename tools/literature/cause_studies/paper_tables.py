"""Extract the two published CAUSE tables, preserving each paper's contrast orientation."""
import csv
import hashlib
import posixpath
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from zipfile import ZipFile


def sheet(file, name, sha):
    with open(file, "rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != sha:
            raise ValueError(f"Unexpected source workbook: {file}")
    with ZipFile(file) as archive:
        workbook = ET.fromstring(archive.read("xl/workbook.xml"))
        relationships = ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
        key = next(s for s in workbook.findall(".//{*}sheet") if s.get("name") == name)
        rid = key.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
        target = next(r.get("Target") for r in relationships if r.get("Id") == rid)
        name = target[1:] if target.startswith("/") else posixpath.join("xl",target)
        strings = []
        if "xl/sharedStrings.xml" in archive.namelist():
            strings = ["".join(t.itertext()) for t in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
        rows = []
        for row in ET.fromstring(archive.read(name)).findall(".//{*}row"):
            fields = {}
            for cell in row.findall("{*}c"):
                column = re.match(r"[A-Z]+", cell.get("r"))[0]
                v = cell.findtext("{*}v")
                if v is not None:
                    fields[column] = strings[int(v)] if cell.get("t") == "s" else v
            rows.append(fields)
        return rows


def write(file, columns, rows):
    with Path(file).open("x",encoding="utf8",newline="") as stream:
        writer=csv.writer(stream, delimiter="\t",lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)


if __name__ == "__main__":
    dcm = sheet("dcm.xlsx","ST29 MR CAUSE","a106f94415b4ca34de14c57dae7cd15d16b1f414c1ced530d20aa2a18ff8490f")
    assert "Z causal" in dcm[1]["H"] and len(dcm[2:-1]) == 6
    write("dcm.tsv",["id","model1","model2","z","published_p"],
          [(r["A"],"causal","sharing",r["H"],r["I"]) for r in dcm[2:-1]])
    mdd = sheet("mdd.xlsx","Sheet1","baa133707a29558ab9f2d3d0f7966216e4c1ad2f49739003c20b7717bb732577")
    assert len(mdd)==19
    mdd = [{mdd[0][k]:v for k,v in r.items() if k in mdd[0]} for r in mdd[1:]]
    write("mdd.tsv",["id","model1","model2","delta_elpd","se_delta_elpd","z"],
          [(r["Direction"]+" "+r["q"],r["model1"],r["model2"],r["delta_elpd"],r["se_delta_elpd"],r["z"]) for r in mdd])
