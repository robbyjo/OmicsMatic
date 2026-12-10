"""Check printed P, PVE and unmasked baseline against the exact released UK Biobank aggregate hits."""
import argparse
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
import fitz

def decimal(s):
    return Decimal(re.sub(r"\s+","",s).replace("−","-").replace("⇥10","e").replace("×10","e"))

def rounding(x,printed):
    return abs(x-printed)<=Decimal(1).scaleb(printed.as_tuple().exponent)/2

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for n in ("xml","pdf","audit","out"):ap.add_argument("--"+n,required=True,type=Path)
    a=ap.parse_args()
    x=a.xml.read_bytes();pdf=a.pdf.read_bytes()
    xs=hashlib.sha256(x).hexdigest();ps=hashlib.sha256(pdf).hexdigest()
    if (xs,ps)!=("35ab6372dcbd6d8b49da5fd2ad4cf3a9d81dcc12d4d86f2dee7fcda17bfa519a","f6dea10db97a09c5146c4489360cd7c70b258012efa4700912a3ca3ea5a061d0"):
        raise ValueError("Public input changed")
    table=ET.fromstring(x).find(".//table-wrap[@id='tbl2']")
    rows=[["".join(c.itertext()) for c in row] for row in table.findall(".//tr")]
    if rows[0][3:7]!=["p value","PVE","p value (SME 0% masked)","p value (MAPIT)"]:
        raise ValueError("Primary table schema differs")
    primary=[("Table 2",r) for r in rows[1:]]
    with fitz.open(stream=pdf,filetype="pdf") as d:
        fields=d[23].get_text().splitlines()
        lines=[s.strip() for s in fields[fields.index("Ref.")+1:] if s.strip()]
    if len(lines)!=18:raise ValueError("Table S3 physical page 24 changed")
    primary += [("Table S3",lines[i:i+9]) for i in (0,9)]
    raw=a.audit.read_bytes();audit=json.loads(raw)
    hits={(r["trait"],h["snp"],h["printed_table"]):h for r in audit["files"].values() for h in r["genomewide_hits"]}
    out=[]
    for table,r in primary:
        trait,rid,pos,p,pve,baseline,mapit=r[:7]
        h=hits.pop((trait.upper(),rid,table))
        if pos.removeprefix("chr")!=str(h["chromosome"])+":"+str(h["position"]):raise ValueError("Position mismatch")
        out.append(dict(table=table,trait=trait,snp=rid,coordinate=pos,printed_p=str(decimal(p)),released_p=h["p"],
                        p_rounds_to_printed=rounding(decimal(h["p"]),decimal(p)),printed_pve=str(decimal(pve)),
                        released_pve=h["pve"],pve_rounds_to_printed=rounding(decimal(h["pve"]),decimal(pve)),
                        unmasked_p=str(decimal(baseline)),mapit_subsample_p=str(decimal(mapit))))
    if hits or len(out)!=11:raise ValueError("Author lead-table coverage is incomplete")
    result=dict(status="PASS",xml_sha256=xs,supplement_sha256=ps,audit_sha256=hashlib.sha256(raw).hexdigest(),rows=out,
                matches_p=sum(r["p_rounds_to_printed"] for r in out),matches_pve=sum(r["pve_rounds_to_printed"] for r in out),
                unmasked_significant=sum(decimal(r["unmasked_p"])<Decimal("5e-8") for r in out),
                precision_rule="Absolute difference is at most half one unit in the last displayed digit. Original probabilities are not clipped or rounded for the genome-wide threshold.")
    with a.out.open("x",encoding="utf8") as f:json.dump(result,f,indent=2);f.write("\n")

if __name__=="__main__":
    main()
