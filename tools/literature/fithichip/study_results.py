"""Compare measured regional calls across the two cell states and to Fig. 4c."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
import pandas as pd
from study_compare import folders, TYPES, digest, failure
from study_original import PEAKS


def coords(frame):
    return set(zip(frame.s1,frame.s2))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("direct","figure","out"):
        p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    figure=json.loads(a.figure.read_text())
    lower,upper=figure["printed_mm9_chr6"]
    a.out.mkdir(exist_ok=False)
    summaries=[];overlaps=[];comp=[];failures=[]
    for mask in PEAKS:
        for fg in TYPES:
            sets={}
            for cond in ("MEF","mESC"):
                missing=failure(a.direct,cond+"-"+mask,fg)
                if missing:
                    failures.append(missing)
                    continue
                paths=folders(a.direct,cond+"-"+mask,fg)
                full,sig,merged=[pd.read_csv(path,sep="\t",usecols=["s1","s2","cc","P-Value_Bias","Q-Value_Bias"],float_precision="round_trip") for path in paths]
                if min(map(len,(full,sig,merged)))==0 or not np.isfinite(full[["P-Value_Bias","Q-Value_Bias"]]).all().all():
                    raise ValueError("Incomplete fit for "+str(paths))
                passed=full[full["Q-Value_Bias"]<.01]
                if coords(passed)!=coords(sig) or len(passed)!=len(sig):
                    raise ValueError("Threshold discrepancy for "+str(paths))
                def inside(frame):
                    return frame[(frame.s1+118500500>=lower)&(frame.s2+118500500<=upper)]
                sets[cond]=[coords(z) for z in (sig,merged,inside(sig),inside(merged))]
                summaries.append({"map":cond,"mask":mask,"foreground":fg,"tested":len(full),
                    "finite_p_q":len(full),"significant":len(sig),"merged":len(merged),
                    "figure_tested":len(inside(full)),"figure_significant":len(inside(sig)),"figure_merged":len(inside(merged))})
                for item in figure["annotated_arrowheads"]:
                    if item["panel"]!=("early" if cond=="MEF" else "final"): continue
                    x,y=item["approx_mm9_pair"]
                    rec={"map":cond,"mask":mask,"foreground":fg,"figure_panel":item["panel"],"approx_mm9_pair":[x,y]}
                    for key,df in (("tested",full),("significant",sig),("merged",merged)):
                        dist=np.maximum(np.abs(df.s1.to_numpy()+118500500-x),np.abs(df.s2.to_numpy()+118500500-y))
                        nearest=int(dist.min())
                        tied=df.iloc[np.flatnonzero(dist==nearest)].sort_values(["Q-Value_Bias","s1","s2"])
                        row=tied.iloc[0]
                        rec[key]={"nearest_anchor_max_distance_bp":nearest,
                            "nearest_pair_mm9_centres":[int(row.s1)+118500500,int(row.s2)+118500500],
                            "raw_count":int(row.cc),"q":float(row["Q-Value_Bias"]),
                            "pairs_within_2kb_each_axis":int(np.count_nonzero(dist<=2000)),
                            "pairs_within_5kb_each_axis":int(np.count_nonzero(dist<=5000))}
                    comp.append(rec)
            if set(sets)!={"MEF","mESC"}: continue
            for name,left,right in zip(("significant","merged","figure_significant","figure_merged"),sets["MEF"],sets["mESC"]):
                union=len(left|right);both=len(left&right)
                overlaps.append({"mask":mask,"foreground":fg,"type":name,"MEF":len(left),"mESC":len(right),
                    "shared_exact_1kb_anchor_pairs":both,"union":union,"Jaccard":both/union if union else None})
    for name,rows in (("STUDY-CALLS.tsv",summaries),("STUDY-OVERLAP.tsv",overlaps)):
        with (a.out/name).open("w",newline="") as stream:
            writer=csv.DictWriter(stream,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
            writer.writeheader();writer.writerows(rows)
    report={"status":"PASS","driver_sha256":digest(Path(__file__)),"figure_sha256":digest(a.figure),
        "region_mm9_chr6_half_open":[118500000,126500000],"figure_4c_window":figure["printed_mm9_chr6"],
        "coordinate_convention":"Original 1-kb anchor centre is local start plus 118500500 bp.",
        "upstream_failures":failures,"complete_foregrounds":len(summaries),"arrow_comparisons":len(comp),
        "nearest_ties":"Minimum maximum-axis error, then lowest q, then lowest local starts.",
        "warning":"Digitized arrows mark heatmap features. Proximity to independently fitted loops cannot establish equality to the unavailable published track BEDPE or scores.",
        "published_arrow_checks":comp}
    (a.out/"STUDY-DIRECT.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
