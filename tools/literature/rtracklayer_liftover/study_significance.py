"""Recompute explicit column/threshold interpretations from P201's released S4 table."""
import argparse
import csv
import json
from pathlib import Path

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("table",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    with a.table.open() as handle:
        it=csv.reader(handle,delimiter="\t")
        header=["row_name"]+next(it)
        names=("var_id","dist_phe_var","adj_beta_pval","adj_emp_pval")
        columns=[header.index(n) for n in names]
        rows=[tuple(r[k] for k in columns) for r in it]
    tests={}
    for idx,field in enumerate(names[2:],2):
        # Rank only observed p-values, matching the finite-population sensitivity.
        pairs=sorted((float(r[idx]),i) for i,r in enumerate(rows) if r[idx]!="NA")
        in_window=lambda i: rows[i][1]!="NA" and abs(int(rows[i][1]))<=250000
        for restricted in (False,True):
            scope=[p for p in pairs if not restricted or in_window(p[1])]
            bh=1.0
            selected={"as_stored":[],"BH":[]}
            for k in range(len(scope),0,-1):
                value,i=scope[k-1]
                bh=min(bh,value*len(scope)/k)
                if in_window(i):
                    if value<.01: selected["as_stored"].append(i)
                    if bh<.01: selected["BH"].append(i)
            for mode,indices in selected.items():
                tests[field+"/"+("window_first" if restricted else "all_then_window")+"/"+mode]={"rows":len(indices),"distinct_var_ids":len({rows[i][0] for i in indices}),"p_values_in_scope":len(scope)}
    a.output.write_text(json.dumps({"source":"P201 S4; absolute dist_phe_var <= 250000 inclusive; stored empirical or beta-corrected P vs BH-adjusted P <0.01. No gene-wise collapse or unknown study selection steps assumed.","published_results":{"cis_sQTLs":6077,"distinct_SNPs":3658},"checks":tests},indent=2)+"\n")
if __name__=="__main__":
    main()
