"""Read P035 Tables 48–49 and audit the published arithmetic average of separately adjusted method values."""
import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path
from openpyxl import load_workbook

KEYS=["stage","dataset","region","cell_class","cell_type","factor"]
METHODS=("ewce","magma","published")


def main():
    arg=argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--book",type=Path,required=True)
    arg.add_argument("--out",type=Path,required=True)
    args=arg.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    book=load_workbook(args.book,data_only=True,read_only=True)
    rows=[]; summaries=[]; keys=set()
    for stage,name in [("fetal","Suppl. Table 48"),("adult","Supp. Table 49")]:
        sheet=book[name]; source=list(sheet.values)
        if list(source[1][:4])!=["Dataset","Region","CellClass","CellType"] or tuple(source[1][i] for i in (4,7,10))!=("SB","Int","P-factor"):
            raise ValueError("Unexpected factor header: "+name)
        if list(source[2][4:13])!=["EWCE","MAGMA","Average"]*3:raise ValueError("Unexpected method columns")
        group=[];worst=[];missing=Counter()
        for n,r in enumerate(source[3:],4):
            if r[0] is None or str(r[0]).startswith("Note."):continue
            if not all(isinstance(v,str) for v in r[:4]):raise ValueError("Unresolved source identity")
            for i,factor in zip((4,7,10),("SB","Int","P-factor")):
                k=(stage,*r[:4],factor)
                if k in keys:raise ValueError("Duplicate source key: "+str(k))
                keys.add(k);v=r[i:i+3]
                norm=[]
                for label,x in zip(METHODS,v):
                    if x is None or str(x).strip() in {"NA","N/A",""}:
                        missing[label]+=1;norm.append(None)
                    elif isinstance(x,(int,float)) and 0<=x<=1:norm.append(float(x))
                    else:raise ValueError("Unexpected probability representation "+str(x))
                group.append((k,n,norm));rows.append((k,n,norm))
                if all(z is not None for z in norm):
                    avg=(norm[0]+norm[1])/2; diff=abs(avg-norm[2])
                    worst.append((diff,k,n,norm,avg))
        def sig(field):return sum(v[field] is not None and v[field]<.05 for _,_,v in group)
        peak=max(worst)
        summaries.append(dict(sheet=name,stage=stage,rows=len(group)//3,factor_combinations=len(group),
             datasets=dict(Counter(k[1] for k,n,v in group if k[-1]=="SB")),method_missing=dict(missing),
             methods_below_0_05={key:sig(i) for i,key in enumerate(METHODS)},both_methods_below_0_05=sum(
             all(x is not None and x<.05 for x in v[:2]) for _,_,v in group),reported_average_compared=len(worst),
             exact_below_threshold_agreement=all((avg<.05)==(v[2]<.05) for _,k,n,v,avg in worst),
             max_abs_rounded_average_difference=peak[0],max_difference_example=dict(key=peak[1],excel_row=peak[2],ewce=peak[3][0],magma=peak[3][1],published=peak[3][2],recalculated=peak[4])))
    for j,label in enumerate(METHODS):
        with (args.out/("STUDY-"+label.upper()+".tsv")).open("w",newline="") as f:
            t=csv.writer(f,delimiter="\t",lineterminator="\n");t.writerow([*KEYS,"average_fdr" if label=="published" else "fdr"])
            for k,n,v in rows:t.writerow([*k,"NA" if v[j] is None else format(v[j],".15g")])
    summary=dict(source="PMC12779569.1/41586_2025_9820_MOESM3_ESM.xlsx",combinations=len(keys),groups=summaries)
    (args.out/"STUDY-TABLES.json").write_text(json.dumps(summary,indent=2)+"\n")

if __name__=="__main__":main()
