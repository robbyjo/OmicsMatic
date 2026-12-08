"""Independently compare the two measured WBC profiles and S8 group means over the original 598 regions."""
import argparse,bisect,collections,csv,json,math,statistics
from pathlib import Path
import numpy as np
from scipy import stats

COLUMNS="chrom start end region overlapping_calls eligible_calls methylated unmethylated depth pooled_fraction mean_site_fraction mean_reported_percent".split()
def tsv(path,cols,rows):
    with path.open("w",newline="") as h:
        t=csv.DictWriter(h,fieldnames=cols,delimiter="\t",lineterminator="\n");t.writeheader();t.writerows(rows)
def load(path):return list(csv.DictReader(path.open(),delimiter="\t"))
def numbers(values):
    mask=np.isfinite(values);return values[mask]
def comp(a,b):
    a,b=np.asarray(a,dtype=float),np.asarray(b,dtype=float);m=np.isfinite(a)&np.isfinite(b);a,b=a[m],b[m]
    if len(a)<2:return dict(n=len(a))
    return dict(n=len(a),pearson=float(np.corrcoef(a,b)[0,1]),spearman=float(stats.spearmanr(a,b)[0]),
        median_signed_percentage_point_difference=float(np.median(a-b)),median_abs_percentage_point_difference=float(np.median(abs(a-b))),RMSE_percentage_points=float(np.sqrt(np.mean((a-b)**2))))
def run(root):
    refs=root/"refs";paper=load(refs/"S8.tsv");res={};vectors={};stable=root/"independent";stable.mkdir(exist_ok=True)
    for sample in ("GSM6810034","GSM6810035"):
        g=collections.defaultdict(list)
        raw=load(root/sample/"source-cpg-counts.tsv")
        for rec in raw:
            c=rec["chrom"];p=int(rec["start"]);a=int(rec["methylated"]);b=int(rec["unmethylated"])
            if 0<a+b<255:g[c].append((p,a,b,int(rec["display_percent"])))
        for c in g:g[c].sort()
        starts={c:[r[0] for r in v] for c,v in g.items()}
        for name in ("literal","one-based-inclusive"):
            for d in (1,31):
                label=f"{sample}-{name}-d{d}";rows=[]
                with (refs/(name+".bed")).open() as fh:
                    for line in fh:
                        c,l,r,n=line.rstrip().split("\t");l,r=int(l),int(r);i=bisect.bisect_left(starts[c],l);j=bisect.bisect_left(starts[c],r)
                        overlapping=g[c][i:j];eligible=[x for x in overlapping if x[1]+x[2]>=d]
                        a=sum(x[1] for x in eligible);b=sum(x[2] for x in eligible);tot=a+b
                        calc=[a/tot,np.mean([x[1]/(x[1]+x[2]) for x in eligible]),np.mean([x[3] for x in eligible])] if tot else ["NA"]*3
                        rows.append(dict(zip(COLUMNS,[c,l,r,n,len(overlapping),len(eligible),a,b,tot,*calc])))
                assert len(rows)==598
                tsv(stable/(label+".tsv"),COLUMNS,rows)
                vals=np.array([float(r["pooled_fraction"])*100 if r["pooled_fraction"]!="NA" else np.nan for r in rows])
                eq=np.array([float(r["mean_site_fraction"])*100 if r["mean_site_fraction"]!="NA" else np.nan for r in rows])
                with_rpt=np.array([float(r["mean_reported_percent"]) if r["mean_reported_percent"]!="NA" else np.nan for r in rows])
                ctrl=[float(v["mean_percent_controls"]) for v in paper];case=[float(v["mean_percent_cases"]) for v in paper]
                res[label]=dict(eligible_regions=int(np.isfinite(vals).sum()),missing_regions=int(np.isnan(vals).sum()),overlapping_CpG_rows=sum(v["overlapping_calls"] for v in rows),
                       eligible_CpG_rows=sum(v["eligible_calls"] for v in rows),methylated=sum(v["methylated"] for v in rows),unmethylated=sum(v["unmethylated"] for v in rows),
                       external_pooled_vs_published_controls=comp(vals,ctrl),external_equal_site_vs_published_controls=comp(eq,ctrl),external_pooled_vs_published_cases=comp(vals,case),
                       external_pooled_vs_equal_site=comp(vals,eq),mean_truncated_percent_vs_exact_equal_site=comp(with_rpt,eq))
                vectors[label]=vals
    cross={f"{layout}-d{d}":comp(vectors[f"GSM6810034-{layout}-d{d}"],vectors[f"GSM6810035-{layout}-d{d}"]) for layout in ("literal","one-based-inclusive") for d in (1,31)}
    (root/"STUDY-REGIONS.json").write_text(json.dumps(dict(status="PASS",table_S8_regions=598,profiles=res,absolute_units="Percent on 0–100 scale. Signed differences are first minus second.",
            independent_WBC_pairwise=cross,warning="White blood cell profiles of two independent atlas samples. Equal weighting, pooled reads, whole blood cell mixture, cohort, assay and strand handling differ from or are unspecified in P174. Empty regions are excluded pairwise. The 598 case-selected regions cannot establish disease specificity."),indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);a=p.parse_args();run(a.root)
