"""Run a secondary consistency check on Supplementary Table 7 of Iyer et al."""
import argparse
import collections
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

url="https://pmc-oa-opendata.s3.amazonaws.com/PMC13447111.1/41588_2026_2661_MOESM4_ESM.xlsx"
expected="eed8ee39f069ff4240c25a57cb27cbc38281dcea4a0452c06af2445a7eed42a2"

def sheet(book,strings,idx):
    with book.open(f"xl/worksheets/sheet{idx}.xml") as doc:
        for _,row in ET.iterparse(doc):
            if not row.tag.endswith("}row"):
                continue
            cells={}
            for c in row.findall("{*}c"):
                v=c.findtext("{*}v")
                if v is not None:
                    cells[re.sub("[0-9]","",c.attrib["r"])]=strings[int(v)] if c.get("t")=="s" else v
            yield cells
            row.clear()

def key(text,group):
    pair,kind=text.rsplit("_",1)
    a,b=sorted(pair.split(" - "))
    return ("Pan-can" if group=="pan_can" else group,a,b,kind)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--xlsx",type=Path,help="Optional pinned workbook. Otherwise read from PMC in memory.")
    for k in ("java","jar","work","receipt"):
        ap.add_argument("--"+k,required=True,type=Path)
    p=ap.parse_args()
    if not __debug__:
        raise RuntimeError("Keep Python assertions enabled")
    if p.xlsx:
        data=p.xlsx.read_bytes()
    else:
        with urllib.request.urlopen(url,timeout=120) as r:
            data=r.read()
    assert hashlib.sha256(data).hexdigest()==expected
    with zipfile.ZipFile(io.BytesIO(data)) as wb:
        strings=["".join(s.itertext()) for s in ET.fromstring(wb.read("xl/sharedStrings.xml"))]
        first=list(sheet(wb,strings,7))[1:]
        second=list(sheet(wb,strings,8))[1:]
    target={key(r["A"],r["B"]) for r in second}
    assert len(target)==len(second)==892 and len(first)==4839
    d=p.work.resolve()
    d.mkdir()
    path=d/"source.tsv"
    cohorts=collections.defaultdict(set)
    signs=collections.defaultdict(set)
    with path.open("w",newline="",encoding="utf-8") as fp:
        w=csv.writer(fp,delimiter="\t",lineterminator="\n")
        w.writerow(["SFE_1","SFE_2","nFDR2","type","Cohort","Panel","Tumor_run","Mapped_Tumor_run"])
        for r in first:
            assert float(r["O"])<.25 and r["Q"]=="1"
            group=r["U"]
            cohorts[group].add(r["R"])
            signs[key(r["W"],group)].add(r["R"])
            # Keep TCGA source strata distinct within a harmonized class. Count TCGA only once.
            panel="WES-"+r["T"] if r["S"]=="WES" else r["S"]
            w.writerow([r["A"],r["B"],r["O"],r["P"],r["R"],panel,r["T"],group])
    out=d/"results"
    proc=subprocess.run([p.java,"-jar",p.jar,"selectsim","replicate","--input",path,"--out",out,
                         "--no-config","--no-log"],capture_output=True,text=True,timeout=180)
    assert proc.returncode==0,proc.stderr[-540:]
    with (out/"replication.tsv").open(encoding="utf-8") as fp:
        results=list(csv.DictReader(fp,delimiter="\t"))
    got={(r["Tumor_run"],r["SFE_1"],r["SFE_2"],r["type"]) for r in results if r["consistent"]=="true"}
    calculated={k for k,v in signs.items() if len(v)>=2 and (k[0]=="Pan-can" or len(cohorts[k[0]])==3)}
    assert got==calculated,(len(got),len(calculated),sorted(got^calculated)[:3])
    pan=lambda keys:{k for k in keys if k[0]=="Pan-can"}
    rec=dict(url=url,bytes=len(data),sha256=expected,jar_sha256=hashlib.sha256(p.jar.read_bytes()).hexdigest(),
             verifier_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
             rows=len(first),published=len(target),recovered=len(got&target),not_recovered=len(target-got),
             absent_from_significant_rows=len(target-set(signs)),additional=len(got-target),
             pan_published=len(pan(target)),pan_matched=len(pan(target&got)),pan_additional=len(pan(got-target)),
             by_group={k:dict(published=sum(v[0]==k for v in target),matched=sum(v[0]==k for v in target&got),
                              additional=sum(v[0]==k for v in got-target),cohorts=len(cohorts[k]))
                       for k in sorted({v[0] for v in target|got})})
    p.receipt.write_text(json.dumps(rec,indent=2)+"\n")
    print({k:v for k,v in rec.items() if k!="by_group"})

if __name__=="__main__":
    main()
