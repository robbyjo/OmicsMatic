"""Compare public 2023 GBM39 graphs and paths with the new GRCh38 reconstruction, in aggregate."""
from collections import Counter
import argparse
import json
from pathlib import Path
import re


def bundle(folder,prefix):
    base=folder/(prefix+"_summary.txt")
    text=base.read_text()
    n=int(re.search(r"^#Amplicons = (\d+)$",text,re.M).group(1))
    counts=Counter()
    keys=Counter()
    cycles=Counter()
    genes=set()
    widths=[]
    for l in text.splitlines():
        if "OncogenesAmplified = " in l:
            genes.update(x for x in l.split(" = ",1)[-1].split(",") if x)
        if "TotalIntervalSize = " in l:widths.append(int(l.split(" = ",1)[1]))
    for i in range(1,n+1):
        base=folder/(prefix+f"_amplicon{i}_graph.txt")
        for l in base.read_text().splitlines():
            f=l.split("\t")
            if f[0] not in ("sequence","concordant","discordant","source"):
                continue
            typ=f[0]; counts[typ]+=1
            # Sequence endpoints are oriented start and end. Adjacencies are undirected.
            coords=tuple(f[1:3]) if typ=="sequence" else tuple(sorted(f[1].split("->")))
            keys[(typ,coords)]+=1
        seg={}
        for l in (folder/(prefix+f"_amplicon{i}_cycles.txt")).read_text().splitlines():
            if l.startswith("Segment\t"):
                f=l.split("\t");seg[int(f[1])]=tuple(f[2:5])
            elif l.startswith("Cycle="):
                path=l.rsplit("Segments=",1)[1].split(",")
                path=tuple((seg[int(s[:-1])] if int(s[:-1]) else ("source",),s[-1]) for s in path)
                # Preserve the original start, sign and order; cyclic rotations can differ.
                cycles[path]+=1
    return n,counts,keys,cycles,genes,sum(widths)


def compare(old,modern):
    a,counts,edges,cycles,genes,width=bundle(old,"GBM39_FF-8_GRCh38")
    b,counts2,edges2,cycles2,genes2,width2=bundle(modern,"aa")
    common=edges&edges2; nc=cycles&cycles2
    return {"deposited_release":"1.3.r6","new_release":"1.6.r2","reference_build":"GRCh38",
            "deposited_amplicons":a,"new_amplicons":b,"deposited_total_interval_bp":width,"new_total_interval_bp":width2,
            "deposited_graph_records":dict(counts),"new_graph_records":dict(counts2),
            "shared_exact_coordinate_graph_records":{k:sum(v for (t,_),v in common.items() if t==k) for k in set(counts)|set(counts2)},
            "deposited_cycle_records":sum(cycles.values()),"new_cycle_records":sum(cycles2.values()),
            "shared_literal_oriented_coordinate_walks":sum(nc.values()),"deposited_reported_oncogenes":len(genes),
            "new_reported_oncogenes":len(genes2),"shared_reported_oncogenes":len(genes&genes2),
            "limits":"The released 2023 BAM is in an archive requiring rehydration. The new result realigns both original read files to the 2026 reference bundle with the current official markdup workflow, then uses the released seeds and current Clarabel. Literal walk matching preserves the original written start, orientation and order."}


if __name__=="__main__":
    p=argparse.ArgumentParser(__doc__);p.add_argument("--historical",type=Path,required=True);p.add_argument("--modern",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    with a.out.open("x") as f:json.dump(compare(a.historical,a.modern),f,indent=2);f.write("\n")
