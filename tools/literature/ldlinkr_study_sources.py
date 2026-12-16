"""Verify the paper-source disclosures in P072 Table 6, P035 Tables 46/47 and P182 Table S12."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re

from ldlinkr_study_inputs import Workbook


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("p035","p072","p182","out"):
        parser.add_argument("--"+name,type=Path,required=True)
    args=parser.parse_args()
    w=Workbook(args.p072,"P072")
    blocks={}
    for i,r in w.rows(6):
        if r.get("B") in ("EAS","EUR"):
            blocks.setdefault((r["A"],r["B"]),[]).append((i,r))
    east,west=blocks["Random-Effect","EAS"],blocks["Random-Effect","EUR"]
    if len(east)!=len(west):
        raise ValueError("Unequal source block lengths")
    columns="ABCDEFGHIJKLMNOPQRSTU"
    different={c:sum(e[1].get(c)!=u[1].get(c) for e,u in zip(east,west)) for c in columns}
    p035=Workbook(args.p035,"P035")
    published_tables={}
    for index in (41,42,47,48):
        rows=list(p035.rows(index))
        published_tables[str(index-1)]={"title":rows[0][1]["A"]}
        if index in (47,48):
            published_tables[str(index-1)].update(columns=rows[1][1],source_rows=len(rows)-2)
    if hashlib.sha256(args.p182.read_bytes()).hexdigest()!="878f81932c483752c6ce2f0f7c8937cfcc3b2f6b8a7599ce4ed5dff59f11924f":
        raise ValueError("Expected deposited P182 Table S12")
    with args.p182.open() as f:
        t=csv.DictReader(f)
        headers=t.fieldnames
        rows=list(t)
    p182={"rows":len(rows),"columns":headers,
          "rows_with_rsid":sum(any(re.search(r"\brs\d+\b",v or "") for v in r.values()) for r in rows)}
    res={"P035_workbook_table_titles":published_tables,"P072_random_effects_author_cells":{
           "EAS_excel_rows":[east[0][0],east[-1][0]],"EUR_excel_rows":[west[0][0],west[-1][0]],"paired_rows":len(east),
           "columns_compared":list(columns),"differing_paired_cells_per_column":different},
         "P182_Table_S12":p182}
    args.out.write_text(json.dumps(res,indent=2,ensure_ascii=False)+"\n")
