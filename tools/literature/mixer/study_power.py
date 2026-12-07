"""Read the projected 90%-yield sample size directly from the original MiXeR plotting function."""
import argparse
import bisect
import csv
import json
import math
import os
import sys
from pathlib import Path


def interpolate(x, y, point):
    if not x[0] <= point <= x[-1] or any(a>=b for a,b in zip(x,x[1:])):
        raise ValueError("Interpolation requires a monotone supported grid.")
    idx=max(1,bisect.bisect_left(x, point))
    weight=(point-x[idx-1])/(x[idx]-x[idx-1])
    return y[idx-1]+weight*(y[idx]-y[idx-1])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("runtime","fits","tables","out"):
        parser.add_argument("--"+key,required=True,type=Path)
    for trait in ("adhd","an"):
        parser.add_argument("--combined-"+trait,type=Path, required=True)
    args=parser.parse_args()
    sys.path.insert(0,str(args.runtime/"precimed"))
    os.environ.setdefault("MPLBACKEND","Agg")
    import matplotlib.pyplot as plt
    from mixer.figures import make_power_plot
    with (args.tables/"univariate.tsv").open() as file:
        published={r["trait"]:r["n_eff_saturation"] for r in csv.DictReader(file,delimiter="\t")}
    rows=[]
    for label,combined in (("ADHD",args.combined_adhd),("AN",args.combined_an)):
        paths=[args.fits/f"rep{n}"/(label+".test1.json") for n in (1,2)]+[combined]
        for case,path in zip(("rep1","rep2","combined"),paths):
            source=json.loads(path.read_bytes())
            x=source["power"]["nvec"]; y=source["power"]["svec"]
            present=source["options"]["trait1_nval"]
            log_n=[math.log10(n) for n in x]
            estimate=10**interpolate(y,log_n,.9)
            explained=interpolate(log_n,y,math.log10(present))
            fig,ax=plt.subplots()
            make_power_plot([source],traits=[label],power_thresh=.9)
            plotted=[line for line in ax.get_lines() if line.get_marker()=="." and len(line.get_xdata())==1]
            current=[line for line in ax.get_lines() if line.get_marker()=="*" and len(line.get_xdata())==1]
            if len(plotted)!=1 or len(current)!=1:
                raise RuntimeError("The original plot did not contain both expected marker points.")
            original_n=10**float(plotted[0].get_xdata()[0]);current_s=float(current[0].get_ydata()[0])
            plt.close(fig)
            if not math.isclose(estimate,original_n,rel_tol=1e-14) or not math.isclose(explained,current_s,rel_tol=1e-14):
                raise ValueError("The published software crossing and independent interpolation differ.")
            rows.append(dict(trait=label,run=case,chromosome=21,grid=len(x),original_current_n=present,
                             fraction_h2_at_current_n=current_s,target_fraction=.9,
                             projected_effective_n=original_n,independent_effective_n=estimate,
                             published_genomewide_effective_n=published[label]))
    with args.out.open("x",newline="",encoding="utf-8") as file:
        w=csv.DictWriter(file,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(rows)


if __name__=="__main__":
    main()
