"""Audit all Shimao S1 human male-X contamination estimates and their paired HapCon intervals."""
import argparse, collections, json, re, statistics
from pathlib import Path
import openpyxl
NUM=r"[-+]?\d+(?:\.\d+)?"
def numeric(value):
    if value is None or value=="–":return None
    return float(str(value).replace("–","-").replace("−","-"))
def hapcon(value):
    if value is None or value=="–":return None
    m=re.fullmatch(rf"\s*({NUM})\s*\(\s*({NUM})\s+-\s+({NUM})\s*\)\s*",str(value).replace("–","-").replace("−","-"))
    if not m:raise ValueError("Unrecognized published HapCon value")
    point,lo,hi=map(float,m.groups());assert lo<=point<=hi
    return point,lo,hi
def audit(xlsx):
    book=openpyxl.load_workbook(xlsx,data_only=True,read_only=True);sheet=book["S1.Sample info."];w=list(sheet.values)
    assert w[1][12:14]==("Contam_ChrX_ANGSD","Contam_ChrX_HapCon")
    records=[dict(sample=row[0],sex=row[1],assay=row[7],angsd=numeric(row[12]),hapcon=hapcon(row[13])) for row in w[2:] if row[1] in ("M","F","U")]
    assert len(records)==len({r["sample"] for r in records})==207
    a=[r for r in records if r["angsd"] is not None];h=[r for r in records if r["hapcon"] is not None];both=[r for r in a if r["hapcon"] is not None]
    assert all(r["sex"]=="M" for r in a+h)
    estimates=[r["angsd"] for r in a];hp=[r["hapcon"][0] for r in both];ap=[r["angsd"] for r in both];d=[x-y for x,y in zip(ap,hp)]
    summary=dict(status="PASS",sheet=sheet.title,participants=len(records),reported_sex=dict(collections.Counter(r["sex"] for r in records)),ANGSD_reported=len(a),
        ANGSD_missing_among_males=sum(r["sex"]=="M" and r["angsd"] is None for r in records),ANGSD_median_fraction=statistics.median(estimates),
        ANGSD_min_fraction=min(estimates),ANGSD_max_fraction=max(estimates),negative_estimates_from_unicode_text=sum(r["angsd"]<0 for r in a),
        HapCon_reported=len(h),both_reported=len(both),paired_median_ANGSD_minus_HapCon=statistics.median(d),paired_correlation=statistics.correlation(ap,hp),
        both_above_5pct=sum(x>.05 and y>.05 for x,y in zip(ap,hp)),ANGSD_only_above_5pct_paired=sum(x>.05>=y for x,y in zip(ap,hp)),HapCon_only_above_5pct_paired=sum(y>.05>=x for x,y in zip(ap,hp)),
        ANGSD_above_5pct=sum(r["angsd"]>.05 for r in a),
        scope="Values are fractions. Blank cells and standalone en dashes mean unavailable. A leading en dash followed by digits denotes a negative published estimate. The study's 12 damage-restricted libraries involve additional contamination assessments.")
    return summary,records
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("xlsx",type=Path);p.add_argument("out",type=Path);p.add_argument("--private-rows",type=Path)
    a=p.parse_args();r,rows=audit(a.xlsx)
    with a.out.open("x") as f:json.dump(r,f,indent=2);f.write("\n")
    if a.private_rows:
        with a.private_rows.open("x") as f:json.dump(rows,f,indent=2);f.write("\n")
