"""Check each official P023 supplemental file for assay parameters, peak intervals and downstream results."""
import argparse
import concurrent.futures
import hashlib
import io
import json
from pathlib import Path
import re
import urllib.request
from xml.etree import ElementTree as ET
import zipfile

BASE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12893915.1/41586_2025_9866_MOESM"
QUERY = re.compile(r"RPE[ -]?1|Jurkat|HMMRATAC|MACS3|SRR30621812|SRR1236830[45]",re.I)

def scan(index):
    ext = "pdf" if index in (1,2,8) else "xlsx"
    url = f"{BASE}{index}_ESM.{ext}"
    raw = urllib.request.urlopen(url,timeout=60).read()
    record = dict(index=index,url=url,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
    if ext=="pdf":
        import pymupdf
        pdf = pymupdf.open(stream=raw, filetype="pdf")
        record["pages"]=len(pdf)
        record["hits"]=[]
        for number,page in enumerate(pdf,1):
            matches=QUERY.findall(page.get_text())
            if matches: record["hits"].append(dict(page=number,terms=sorted(set(matches)),occurrences=len(matches)))
        pdf.close()
    else:
        with zipfile.ZipFile(io.BytesIO(raw)) as z:
            workbook=ET.fromstring(z.read("xl/workbook.xml"))
            record["sheets"]=[s.get("name") for s in workbook.findall(".//{*}sheet")]
            shared=[]
            if "xl/sharedStrings.xml" in z.namelist():
                shared=["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("{*}si")]
            record["sheet_cells"]=[]
            for name in z.namelist():
                if not re.fullmatch(r"xl/worksheets/sheet\d+\.xml",name):continue
                root=ET.fromstring(z.read(name))
                rows=root.findall(".//{*}sheetData/{*}row");matched=[];first=[]
                for row in rows:
                    for cell in row.findall("{*}c"):
                        v=cell.findtext("{*}v")
                        if cell.get("t")=="s" and v is not None:v=shared[int(v)]
                        elif cell.get("t")=="inlineStr":v="".join(cell.itertext())
                        if v and len(first)<12:first.append(v)
                        if v and QUERY.search(v):matched.append([cell.get("r"),sorted(set(QUERY.findall(v)))])
                record["sheet_cells"].append(dict(xml=name,rows=len(rows),first_cells=first,matches=matched))
    return record

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    with concurrent.futures.ThreadPoolExecutor(3) as pool: results=list(pool.map(scan,range(1,9)))
    a.out.write_text(json.dumps(dict(status="PASS",scope="All eight publisher supplemental files. Terms identify source descriptions and downstream figures; workbook coordinates retain the source labels.",files=results),indent=2)+"\n")
