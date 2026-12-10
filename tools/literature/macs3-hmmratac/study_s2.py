"""Cross-check the seven published K562 S-LDSC rows and establish which study-cell results have a second released copy."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import runpy
import urllib.request
from xml.etree import ElementTree as ET
import zipfile

SUMMARY="data/LDSC/result_summary/Effect_Z_summary.txt"
TABLE="https://pmc-oa-opendata.s3.amazonaws.com/PMC12893915.1/41586_2025_9866_MOESM4_ESM.xlsx"
def compare(stage):
    os.chdir(stage)
    source=runpy.run_path(str(Path(__file__).with_name("study_zenodo.py").resolve()))
    with zipfile.ZipFile(source["store"]) as z:result_data=z.read(SUMMARY)
    grid=list(csv.DictReader(io.StringIO(result_data.decode()),delimiter="\t"))
    counts=Counter(r["CELL"] for r in grid);lookup={(r["TRAIT"],r["CELL"]):r for r in grid}
    assert len(lookup)==len(grid)==4446 and len(counts)==19 and set(counts.values())=={234}
    raw=urllib.request.urlopen(TABLE,timeout=45).read(); rows=[]
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        ss=["".join(c.itertext()) for c in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("{*}si")]
        for row in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//{*}sheetData/{*}row"):
            cols=[]
            for cell in row.findall("{*}c"):
                v=cell.findtext("{*}v")
                if v is not None:cols.append(ss[int(v)] if cell.get("t")=="s" else v)
            if cols:rows.append(cols)
    header=rows[0];pairs=[];missing=Counter()
    for rownum,vals in enumerate(rows[1:],2):
        r=dict(zip(header,vals));k=(r["TRAIT_ID"].removesuffix("_irnt"),r["Cell_type"])
        match=lookup.get(k)
        if not match:
            missing[k[1]]+=1
            continue
        values={}
        for field,col in (("Enrichment","Enrichment"),("Coefficient_z.score","Z")):
            v=float(match[col]); table=float(r[field]);rounded=float(format(v,".2g"))
            values[field]=dict(source_unrounded=v,table=table,source_rounded_2sf=rounded,matches=rounded==table)
        pairs.append(dict(row=rownum,trait=r["TRAIT_ID"],cell=k[1],comparisons=values))
    assert len(pairs)==14 and {v["cell"] for v in pairs}=={"K562","CD4"}
    cd4=[p for p in pairs if p["cell"]=="CD4"]
    pairs=[p for p in pairs if p["cell"]=="K562"]
    assert len(pairs)==len(cd4)==7
    return dict(status="PASS",scope="Comparison of two original, already released S-LDSC products; measures consistency and source availability. No regression was refitted.",source_member=SUMMARY,source_sha256=hashlib.sha256(result_data).hexdigest(),source_cells=counts,source_rows=len(grid),table=TABLE,table_sha256=hashlib.sha256(raw).hexdigest(),table_rows=len(rows)-1,comparisons=pairs,same_label_other_source=dict(cell="CD4",explanation="The archive includes the hematopoietic-panel CD4 annotation; the additional cell-type analysis used ENCODE ENCFF246KRE. A matching cell label alone does not establish input identity.",rows=cd4,fields_equal_at_two_significant_figures=sum(f["matches"] for p in cd4 for f in p["comparisons"].values())),unmatched_cells=missing,matches_at_two_significant_figures=sum(f["matches"] for p in pairs for f in p["comparisons"].values()),fields_compared=2*len(pairs))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);a=p.parse_args();stage=a.stage.resolve();j=compare(stage)
    (stage/"STUDY-S2-COMPARISON.json").write_text(json.dumps(j,indent=2)+"\n")
