"""Compare every Java output field with direct NumPy group arithmetic and the original mouse-fold results."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from tissue.experiments import measure_calibration_error


def evaluate(rows):
    testing=rows[(rows.predicted!=0)&(rows.uncertainty!=0)&(rows.observed!=0)]
    widths=(testing.upper-testing.lower)
    widths=widths[np.isfinite(widths)]
    covered=((testing.lower<testing.observed)&(testing.observed<testing.upper)).sum()
    return dict(rows=len(rows),eligible=len(testing),covered=int(covered),coverage=covered/len(testing) if len(testing) else np.nan,
                missing_bounds=int((testing.lower.isna()|testing.upper.isna()).sum()),finite_widths=len(widths),mean_finite_width=widths.mean())


def compare(raw,products):
    data=pd.read_csv(raw/"intervals.tsv.gz",sep="\t",dtype={"fold":str})
    orig=json.loads((raw/"original.json").read_bytes())
    source=pd.read_csv(products/"coverage.tsv",sep="\t",dtype={"id":str})
    areas=pd.read_csv(products/"calibration-error.tsv",sep="\t",dtype={"id":str})
    fields=["rows","eligible","covered","coverage","missing_bounds","finite_widths","mean_finite_width"]
    expected={}; curves={}; widths={}; max_delta=0.
    def add(a,k,id,stats):
        expected[(a,k,str(id))]=stats;curves.setdefault((k,str(id)),[]).append(stats["coverage"])
    for a,df in data.groupby("alpha",sort=True):
        fold_fractions=[]; weights=[]
        for kind in ["fold","gene","cell"]:
            for id, subset in df.groupby(kind,sort=True):
                stats=evaluate(subset)
                add(a,kind,id,stats)
                if kind=="fold":
                    fold_fractions.append(stats["coverage"]);weights.append(subset.gene.nunique())
                if kind=="gene":
                    original=next(v["coverage"] for v in orig["gene_curves"] if v["gene"]==id and v["alpha"]==a)
                    assert np.isclose(original,stats["coverage"],equal_nan=True)
        stats=evaluate(df)
        add(a,"overall","pooled",stats)
        avg=np.average(fold_fractions,weights=weights)
        add(a,"overall","fold_weighted",dict(stats,coverage=avg))
        widths[str(a)]=dict(nominal=1-a,eligible=stats["eligible"],coverage=avg,mean_width=stats["mean_finite_width"])
    for row in source.itertuples(index=False):
        d=expected.pop((row.alpha,row.stratum,row.id))
        for field in fields:
            actual=getattr(row,field);target=d[field]
            if np.isnan(target):assert np.isnan(actual);continue
            np.testing.assert_allclose(actual,target,rtol=1e-12,atol=1e-13)
            max_delta=max(max_delta,abs(actual-target))
    assert not expected
    alphas=np.array(sorted(data.alpha.unique())); d={"s":{"1-alpha":1-alphas,"ind_gene_results":{}}}
    exp_area={}
    for (kind,id),samples in curves.items():
        d["s"]["test"]=np.array(samples);exp_area[kind,id]=measure_calibration_error(d,"s")
        if kind=="gene":d["s"]["ind_gene_results"][id]=dict(test=np.array(samples),**{"1-alpha":1-alphas})
    exp_area["gene_mean","all"]=measure_calibration_error(d,"s",method="gene")
    for row in areas.itertuples(index=False):
        target=exp_area.pop((row.stratum,row.id));assert np.isclose(row.absolute_error_area,target,atol=1e-13,equal_nan=True)
    assert not exp_area
    return dict(spatial_cells=orig["spatial_cells"],reference_cells=orig["rna_cells"],genes=orig["genes"],alpha_levels=len(alphas),
                tested_intervals=len(data),coverage_rows=len(source),checked_coverage_fields=7*len(source),checked_calibration_areas=len(areas),
                max_abs_output_difference=float(max_delta),fold_weighted_coverage=widths,
                source_fold_weighted_calibration_area=float(areas.loc[(areas.stratum=="overall")&(areas.id=="fold_weighted"),"absolute_error_area"].iloc[0]))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("raw",type=Path);p.add_argument("products",type=Path);p.add_argument("jar",type=Path);p.add_argument("out",type=Path)
    args=p.parse_args()
    profiles={name:compare(args.raw/name,args.products/name) for name in ("Dataset3","Dataset11")}
    report=dict(status="PASS",species="Mus musculus",jar_sha256=hashlib.sha256(args.jar.read_bytes()).hexdigest(),
                dataset_release="10.5281/zenodo.8259942",profiles=profiles,
                total_intervals=sum(x["tested_intervals"] for x in profiles.values()),
                total_coverage_fields=sum(x["checked_coverage_fields"] for x in profiles.values()),
                total_areas=sum(x["checked_calibration_areas"] for x in profiles.values()),
                scope="Ten outer and ten inner folds on systematically selected measured cells and shared genes; the published Figure 2f uses the full panels.")
    args.out.write_text(json.dumps(report,indent=2)+"\n")
