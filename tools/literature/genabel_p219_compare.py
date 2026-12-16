#!/usr/bin/env python3
"""Aggregate retrospective skin pedigree comparisons without releasing participant rows."""
import argparse
import json
from pathlib import Path
import numpy as np
from genabel_p219_blocks import build_design, rows
from genabel_p219_models import cases, key


def numbers(lines, col):
    return np.array([float("nan") if row[col] in {"NA","NaN","nan",""} else float(row[col]) for row in lines])


def diff(a,b):
    ok=np.isfinite(a)&np.isfinite(b)
    delta=np.abs(a[ok]-b[ok])
    rho=None
    if ok.sum()>1 and np.std(a[ok])>0 and np.std(b[ok])>0:
        rho=float(np.corrcoef(a[ok],b[ok])[0,1])
    return {"jointly_finite":int(ok.sum()),"finite_a":int(np.isfinite(a).sum()),"finite_b":int(np.isfinite(b).sum()),
            "max_abs":float(delta.max()) if delta.size else None,"rms":float(np.sqrt(np.mean(delta**2))) if delta.size else None,"correlation":rho}


def read_case(path):
    f=rows(path/"fit.tsv")[0]
    return {"fit":{k:float(f[k]) for k in ("n","h2","total_variance","genetic_variance","environmental_variance","minimum")},
            "r":rows(path/"residuals.tsv"),"b":rows(path/"fixed-effects.tsv")}


def compare(a,b):
    assert [q["id"] for q in a["r"]]==[q["id"] for q in b["r"]]
    ta=[q["term"] for q in a["b"]];tb=[q["term"] for q in b["b"]]
    assert len(ta)==len(tb)
    out={k:abs(a["fit"][k]-b["fit"][k]) for k in a["fit"]}
    if ta==tb:
        out["coefficient"]=diff(numbers(a["b"],"estimate"),numbers(b["b"],"estimate"))
    out["term_labels_identical"]=ta==tb
    for k in ("residualY","pgresidualY","grresidualY"):
        out[k]=diff(numbers(a["r"],k),numbers(b["r"],k))
    return out

def main(stage,jar_sha):
    cohort=json.loads((stage/"P219-SKIN-COHORT.json").read_text())
    routes=("stock","adapter","native","blocks")
    statuses={r:json.loads((stage/r/"status.json").read_text()) for r in routes}
    jobs=list(cases(cohort))
    assert all([t["case"] for t in statuses[r]]==[key(t) for t in jobs] for r in routes)
    ph=rows(stage/"inputs/phenotypes.tsv");kin=rows(stage/"inputs/pedigree.tsv");ids=[s["id"] for s in ph]
    phi=np.array([[float(s[t]) for t in ids] for s in kin])
    i,j=np.where(np.triu(phi,1)==.5);designs={}
    for name in ("full","age-bmi"):
        terms,x=build_design(ph,name)
        designs[name]={"columns":len(terms),"rank":int(np.linalg.matrix_rank(x)),"within_MZ_rank":int(np.linalg.matrix_rank(x[i]-x[j]))}
    data=[]
    for idx,model in enumerate(jobs):
        t,design,fixed,relation=model
        z={r:read_case(stage/r/key(model)) for r in routes if statuses[r][idx]["returncode"]==0}
        pairs={"stock_adapter":("stock","adapter"),"stock_native":("stock","native"),"blocks_native":("blocks","native"),"blocks_stock":("blocks","stock")}
        row={"trait":t,"design":design,"fixed":fixed,"relationships":relation,
             "fit":{r:c["fit"] for r,c in z.items()},"comparison":{k:compare(z[a],z[b]) for k,(a,b) in pairs.items() if a in z and b in z}}
        if "blocks" in z and fixed=="free":
            curve=rows(stage/"blocks"/key(model)/"profile.tsv")
            row["independent_profile_at"]={k:float(min(curve,key=lambda q:abs(float(q["h2"])-float(k)))["minus_twice_loglik_constant_omitted"]) for k in ["0","0.99","0.9999","0.99999999"]}
        data.append(row)
    full=[r for r in data if r["design"]=="full" and r["fixed"]=="free"]
    summary={}
    for route in routes:
        hs=[x["fit"][route]["h2"] for x in full if route in x["fit"]]
        summary[route]={"completed_free_full":len(hs),"h2_below_1e-6":sum(h<1e-6 for h in hs),"h2_above_1_minus_1e-6":sum(h>1-1e-6 for h in hs)}
    controls={}
    for r in routes:
        a=stage/r/key(("cg01543583","full","0.4","pedigree"));b=stage/r/key(("cg01543583","full","0.4","unrelated"))
        if a.joinpath("fit.tsv").exists() and b.joinpath("fit.tsv").exists():
            controls[r]=compare(read_case(a),read_case(b))
    actual={k:{"completed":sum(z["returncode"]==0 for z in v),"failed":[z["case"] for z in v if z["returncode"]!=0]} for k,v in statuses.items()}
    out={"geo":"GSE90124","cohort":322,"paper_doi":"10.1016/j.ajhg.2024.07.010","jar_sha256":jar_sha,
         "cases":len(jobs),"routes":actual,"designs":designs,"full_free_estimator_boundaries":summary,
         "pedigree_vs_identity_fixed_0.4_cg01543583":controls,"models":data}
    (stage/"P219-SKIN-RESULTS.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("stage",type=Path)
    cli.add_argument("jar_sha")
    main(**vars(cli.parse_args()))
