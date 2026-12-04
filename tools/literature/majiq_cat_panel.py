"""Recover the exact P223 expressed-neurological-gene filter from the public AJHG supplement."""
import csv
import hashlib
import io
import json
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path
from urllib.request import urlopen

SOURCE = "https://s3.amazonaws.com/pmc-oa-opendata/PMC11339655.1/mmc2.xlsx"
SHA256 = "5c2e1da55f2c1ea052983061f8935cfae893732fedc6f5986cdc5ba1f47146da"


def main():
    payload = urlopen(SOURCE,timeout=60).read() if len(sys.argv)==2 else Path(sys.argv[2]).read_bytes()
    if hashlib.sha256(payload).hexdigest()!=SHA256:
        raise ValueError("The versioned public supplement differs from the reviewed workbook.")
    with zipfile.ZipFile(io.BytesIO(payload)) as archive:
        book=ET.fromstring(archive.read("xl/workbook.xml"))
        sheet,=[s for s in book.findall(".//{*}sheet") if s.get("name")=="Table S12"]
        rid=sheet.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
        rels=ET.fromstring(archive.read("xl/_rels/workbook.xml.rels"))
        target,=[s.get("Target") for s in rels if s.get("Id")==rid]
        location=target.lstrip("/") if target.startswith("/") else "xl/"+target
        strings=["".join(n.itertext()) for n in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
        rows=ET.fromstring(archive.read(location)).findall(".//{*}row")
    all_genes,silent=[],[]
    started=False
    for row in rows:
        cells={}
        for c in row.findall("{*}c"):
            v=c.findtext("{*}v","")
            if v:
                col="".join(x for x in c.get("r") if x.isalpha())
                cells[col]=strings[int(v)] if c.get("t")=="s" else v
        if started:
            if cells.get("B"): all_genes.append(cells["B"])
            if cells.get("C"): silent.append(cells["C"])
        elif cells.get("B")=="3000 Neuological Disease Genes" and cells.get("C")=="516 Silent Neurological Disease Genes":
            started=True
    silent_set=set(silent)
    if (len(all_genes),len(set(all_genes)),len(silent),len(silent_set))!=(3000,3000,516,516) or not silent_set.issubset(all_genes):
        raise ValueError("Unexpected panel size, duplicate symbol or unknown silent gene.")
    expressed=[g for g in all_genes if g not in silent_set]
    out=Path(sys.argv[1])
    out.mkdir()
    with (out/"paper-panel.tsv").open("w",newline="") as stream:
        writer=csv.writer(stream,delimiter="\t",lineterminator="\n")
        writer.writerow(["gene_name","silent"])
        writer.writerows((g,int(g in silent_set)) for g in all_genes)
    (out/"expressed-genes.txt").write_text("".join(g+"\n" for g in expressed),newline="\n")
    (out/"source.json").write_text(json.dumps(dict(source=SOURCE,bytes=len(payload),sha256=SHA256,
        worksheet="Table S12",neurological_genes=len(all_genes),silent=len(silent),expressed=len(expressed)),indent=2)+"\n")


if __name__=="__main__":
    main()
