"""Recover the two P078 cohort lists privately from published Notes 4 and 7, and match AADR janno rows.

Supply the three public ancient AADR v62 1240K Poseidon janno files from the previous
AADR-REFERENCES receipt. This command emits only private working inputs and aggregate QC.
"""
import argparse
import collections
import csv
import json
from pathlib import Path
import re

def main(root,jannos):
    import fitz
    doc=fitz.open(root/"supp.pdf")
    high,negative=[set(re.findall(r"\bI\d{4,5}\b",doc[i].get_text())) for i in [11,18]]
    assert len(high)==4 and len(negative)==13 and high.isdisjoint(negative)
    entries=[]
    for f in jannos:
        for row in csv.DictReader(f.open(encoding="utf-8-sig"),delimiter="\t"):
            if row["Poseidon_ID"].split(".")[0] in high|negative:
                row["package"]=f.stem
                entries.append(row)
    assert {r["Poseidon_ID"].split(".")[0] for r in entries}==high|negative
    (root/"selected-aadr-meta.json").write_text(json.dumps(entries,indent=2)+"\n")
    (root/"negative-ids.txt").write_text("\n".join(sorted(negative))+"\n")
    counts={}
    for group,ids in [("high_coverage",high),("negative_chr3",negative)]:
        plist=[r for r in entries if r["Poseidon_ID"].split(".")[0] in ids]
        dip={r["Poseidon_ID"].split(".")[0] for r in plist if r["Genotype_Ploidy"]=="diploid"}
        counts[group]=dict(study_people=len(ids),public_diploid_people=len(dip),diploid_pairs=len(dip)*(len(dip)-1)//2)
    return counts

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("private_root",type=Path);p.add_argument("janno",nargs="+",type=Path)
    a=p.parse_args()
    print(json.dumps(main(a.private_root,a.janno),indent=2))
