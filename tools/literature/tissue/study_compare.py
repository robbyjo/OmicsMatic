"""Independently quantify direct/packaged agreement without discarding missing or alternative results."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd


def read(p):
    return pd.read_csv(p,sep="\t",index_col=0,float_precision="round_trip")


def delta(a,b):
    assert set(a.index)==set(b.index) and set(a)==set(b)
    x=a.to_numpy(dtype=float);y=b.loc[a.index,a.columns].to_numpy(dtype=float)
    mask=np.isfinite(x)&np.isfinite(y);absence=(np.isnan(x)!=np.isnan(y))|(np.isposinf(x)!=np.isposinf(y))|(np.isneginf(x)!=np.isneginf(y))
    return dict(values=int(x.size),finite=int(mask.sum()),nonfinite_mismatches=int(absence.sum()),
       max_abs=float(np.abs(x[mask]-y[mask]).max()) if mask.any() else None,
       max_scaled=float((np.abs(x[mask]-y[mask])/np.maximum(1,np.abs(x[mask]))).max()) if mask.any() else None)


def run(stage,folder):
    base=stage/"analysis/ventricle";out=stage/"analysis"/folder
    cols=["variability","scores","residuals","groups","lower","upper"]
    numerics={}
    for i in range(10):
        d=base/("primary-"+str(i)+"-pc1")
        numerics[i]={k:{s:delta(read(d/(s+".tsv.gz")),read((out/(("original-positive-" if k=="original" else "native-")+str(i)))/(s+".tsv"))) for s in cols} for k in ("native","original")}
    f0=base/"primary-0-pc1";direct=base/"direct"
    curves=pd.read_csv(out/"evaluation/coverage.tsv",sep="\t");errors=[]
    for c in json.loads((stage/"STUDY-INTERVALS.json").read_bytes())["coverage_by_alpha"]:
        for key in ("pooled","fold_weighted"):
            row=curves[(curves.stratum=="overall")&(curves.id==key)&(curves.alpha==c["alpha"])].iloc[0]
            assert row.covered==c["covered"] and row.eligible==c["eligible"]
            errors.append(abs(row.coverage-c[key]))
    direct_mi=read(direct/"mi.tsv");direct_mi.columns=[s.rsplit("_",1)[1] for s in direct_mi]
    o=read(out/"original-positive-0/mi.tsv");o.columns=[s.rsplit("_",1)[1] for s in o.columns]
    native=read(out/"mi/mi.tsv")[list(direct_mi)]
    mi={k:{col:delta(direct_mi[[col]],d[[col]]) for col in direct_mi} for k,d in (("original",o),("native",native))}
    mi["nominal_p_below_0_05"]={k:int((d.pvalue<.05).sum()) for k,d in (("direct",direct_mi),("original",o),("native",native))}
    adj=out/"native-from-coordinates";g1=read(f0/"groups.tsv.gz");g2=read(adj/"groups.tsv").loc[g1.index,g1.columns]
    pairs=set(zip(g1.to_numpy().ravel(),g2.to_numpy().ravel()))
    inferred=dict(one_to_one_group_labels=len(set(a for a,b in pairs))==len(set(b for a,b in pairs))==len(pairs),group_pairs=sorted([list(map(float,t)) for t in pairs]),
                  estimates={s:delta(read(f0/(s+".tsv.gz")),read(adj/(s+".tsv"))) for s in cols if s!="groups"})
    pre=delta(read(f0/"predicted.tsv.gz"),read(out/"cross-fit/predictions.tsv"))
    decisions={}
    for t in sorted((stage/"analysis/published").glob("*.tsv")):
        res=pd.read_csv(out/("reported-"+t.stem)/"results.tsv",sep="\t");lists=json.loads(t.with_name(t.stem+"-listed.json").read_bytes())
        status=["UP" if g in lists["up"] else "DOWN" if g in lists["down"] else "UNSELECTED" for g in res.reported_gene]
        calls=[x if x in ("UP","DOWN") else "UNSELECTED" for x in res.decision];assert status==calls
        decisions[t.stem]=dict(rows=len(res),matched=len(res),up=int((res.decision=="UP").sum()),down=int((res.decision=="DOWN").sum()))
    sens={}
    for variant in ("primary-0-pc2","counts-0-pc1"):
        d=base/variant
        sens[variant]={s:delta(read(f0/(s+".tsv.gz")),read(d/(s+".tsv.gz"))) for s in ["predicted","lower","upper"]}
    values=[z for v in numerics.values() for q in v.values() for z in q.values()]
    shared_ok=all(z["nonfinite_mismatches"]==0 and z["max_scaled"]<1e-8 for z in values)
    rest=[pre,*inferred["estimates"].values(),*mi["native"].values(),*mi["original"].values()]
    status="PASS" if shared_ok and max(errors)<1e-10 and all(z["nonfinite_mismatches"]==0 and z["max_scaled"]<1e-8 for z in rest) else "PASS_WITH_DISCREPANCIES"
    result=dict(status=status,jar_sha256=(out/"artifact.txt").read_text(),folds=numerics,source_evaluation=dict(alphas=5,max_abs_difference=max(errors)),
                multiple_imputation=mi,native_from_coordinates=inferred,fold_zero_native_crossfit=pre,published_concordant_tests=decisions,
                sensitivity=sens,source_max_scaled_difference_fixed_groups=max(z["max_scaled"] for z in values),original_exact_settings_failures={})
    for i in range(10):
        log=(stage/"analysis"/f"fold-{i}.log").read_text().splitlines()
        result["original_exact_settings_failures"][str(i)]=log[-1] if log[-1].startswith("ValueError") else "Original 15-PC fold succeeded"
    (stage/"STUDY-PACKAGE.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("--name",default="qualified");a=p.parse_args();run(a.stage,a.name)
