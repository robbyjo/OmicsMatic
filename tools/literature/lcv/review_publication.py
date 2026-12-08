"""Audit released LCV lead tables and distinguish authors' heart-attack and later CAD endpoints."""
import argparse
import collections
import hashlib
import json
import re
import unicodedata
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

XML = {"s":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
LABELS={"LDL","HDL","Triglycerides"}


def rows(path):
    with zipfile.ZipFile(path) as z:
        strings=["".join(v.itertext()) for v in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("s:si", XML)]
        table=ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        for row in table.findall(".//s:row",XML):
            cells={}
            for cell in row:
                value=cell.findtext("s:v",None,XML)
                if value is not None:
                    key=re.match(r"[A-Z]+",cell.attrib["r"]).group()
                    cells[key]=strings[int(value)] if cell.attrib.get("t")=="s" else value
            yield cells


def journal_rows(path):
    table,=ET.parse(path).findall(".//table-wrap")
    for row in table.findall(".//tr"):
        yield ["".join(c.itertext()).strip() for c in row if c.tag in ("td","th")]


def normalized(value):
    return " ".join(unicodedata.normalize("NFKC",value).lower().replace("–","-").replace("−","-").split())


def number(s):
    text=normalized(s).replace(" ","")
    if "·10" in text or "×10" in text:
        a,b=re.split("[·×]10",text)
        return float(a)*10**int(b)
    return float(text)


def estimate(s):
    return [float(x.strip()) for x in normalized(s).rstrip(")").split("(")]


def audit(root):
    published=ET.parse(root/"publication/article")
    paper=" ".join("".join(v.itertext()) for v in published.findall(".//body//p"))
    assert "429 trait pairs" in paper and "59 significant trait pairs" in paper
    source=list(rows(root/"refs/original-S12.xlsx"))
    assert source[1]["C"]=="LCV pval"
    summary=source[2:]
    bypair={(normalized(r["A"]),normalized(r["B"])):r for r in summary}
    assert len(bypair)==len(summary)==429
    ranked=sorted(summary,key=lambda r:float(r["C"]))
    passing=[i for i,r in enumerate(ranked,1) if float(r["C"])<=.01*i/len(ranked)]
    sig=ranked[:max(passing,default=0)]
    count60=sum(estimate(r["E"])[0]>.6 for r in sig)
    leads=[]
    for cells in journal_rows(root/"publication/article"):
        if len(cells)<5 or "(" not in cells[3] or not cells[3][0] in "0123456789−-":continue
        key=tuple(normalized(v) for v in cells[:2])
        # Literal Table S12 misspells “children” in the male phenotype.
        key=tuple("number chileren - male" if v=="number children - male" else v for v in key)
        if key not in bypair:
            matches=[k for k in bypair if all(x.replace(" ","")==y.replace(" ","") for x,y in zip(key,k))]
            if len(matches)!=1:raise ValueError("Unresolved Table 1 trait labels: "+str(key))
            key=matches[0]
        item=bypair[key]
        leads.append(dict(traits=cells[:2],rho_same=estimate(cells[3])==estimate(item["D"]),
                          gcp_same=estimate(cells[4])==estimate(item["E"]),p_table1=number(cells[2]),p_s12=float(item["C"])))
    mi=[dict(traits=[r["A"],r["B"]],p=float(r["C"]),rho_se=estimate(r["D"]),gcp_se=estimate(r["E"])) for r in summary
        if "Heart attack" in [r["A"],r["B"]] and bool(LABELS.intersection([r["A"],r["B"]]))]
    assert len(leads)==30 and len(mi)==3
    later={}
    for row in journal_rows(root/"publication/morrison.xml"):
        if row and re.fullmatch(r"(LDL|HDL|TG)\s*→\s*CAD",row[0]):
            later[row[0].split()[0].lower()]=dict(gcp=number(row[7]),p_gcp_zero=number(row[8]),publication_string=row[8])
    assert len(later)==3
    return dict(status="PASS",original_article="10.1038/s41588-018-0255-0",source="Table 1 and Supplementary Table 12",
       original_traits=52,screened_pairs=52*51//2,selected_pairs=len(summary),reported_FDR_significant=59,
       BH_1pct_reconstructed=len(sig),reported_high_GCP=30,high_GCP_using_printed_values=count60,
       original_Table1_rows=len(leads),rho_and_se_matching=sum(v["rho_same"] for v in leads),
       gcp_and_se_matching=sum(v["gcp_same"] for v in leads),
       p_values_capped_in_both_comparisons=sum(v["p_table1"]<1e-20 and abs(v["p_s12"]-1e-20)<1e-32 for v in leads),
       targeted_published_original_MI=mi,independent_publication="10.1038/s41588-020-0631-4",
       independent_Table1_CAD=later,public_table_sha256=hashlib.sha256((root/"refs/original-S12.xlsx").read_bytes()).hexdigest())


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("root",type=Path);a=parser.parse_args()
    print(json.dumps(audit(a.root),indent=2))
