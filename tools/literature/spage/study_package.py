"""Compare original and packaged SpaGE on true P009/Allen cell-type-matched mouse clock inputs."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from study_clock import model, restore_state, tab


def run(jar,op,out,**args):
    cmd=["java","-Xmx12g","-jar",str(jar),"spage",op]
    for k,v in args.items():cmd.extend(["--"+k.replace("_","-"),str(v)])
    rec=subprocess.run(cmd+["--out",str(out)],capture_output=True,text=True)
    (out.parent/(out.name+".command.log")).write_text(rec.stdout+rec.stderr)
    if rec.returncode:raise RuntimeError(f"{op} exit {rec.returncode}. Inspect {out.name}.command.log")


def frame(p):
    return pd.read_csv(p,sep="\t",index_col=0,float_precision="round_trip")


def delta(a,b):
    assert a.index.equals(b.index) and list(a)==list(b) and np.array_equal(np.isfinite(a),np.isfinite(b))
    x=a.to_numpy();y=b.to_numpy();d=x-y
    return dict(values=int(x.size),mean_abs_difference=float(np.nanmean(np.abs(d))),max_abs_difference=float(np.nanmax(np.abs(d))),
                rmse=float(np.sqrt(np.nanmean(d*d))),finite_values=int(np.isfinite(d).sum()),
                flattened_pearson=float(np.corrcoef(x.ravel(),y.ravel())[0,1]) if x.size else None)


def old_contrast(age,meta):
    z=meta.copy();z["pred_age"]=age
    old=z[z.age=="90wk"];types=["LPS","AGING"]
    ages=[[g["pred_age"].to_numpy() for _,g in old[old.cohort==typ].groupby("donor_id",sort=True)] for typ in types]
    effect=float(np.median(np.concatenate(ages[0]))-np.median(np.concatenate(ages[1])))
    rng=np.random.RandomState(719);trials=[]
    for _ in range(1000):
        a,b=[np.concatenate([g[j] for j in rng.choice(len(g),len(g),replace=True)]) for g in ages]
        trials.append(np.median(a)-np.median(b))
    return dict(old_cells={t:sum(map(len,g)) for t,g in zip(types,ages)},old_mice={t:len(g) for t,g in zip(types,ages)},
                effect_months=effect,bootstrap_95pct_months=np.quantile(trials,[.025,.975]).tolist(),bootstrap_seed=719,
                bootstrap_unit="resample donors with replacement within each condition, pool all selected cells, compute difference of medians")


def test(stage,slug,jar,name):
    src=stage/"analysis"/slug;out=src/name;out.mkdir()
    raw=frame(src/"direct-predictions.tsv.gz")
    shared=frame(src/"spatial.tsv.gz");ref=frame(src/"reference.tsv.gz")
    common=dict(spatial=src/"spatial.tsv.gz",reference=src/"reference.tsv.gz",genes=src/"genes.txt",n_pv=15,rng_state=src/"rng-state.json")
    run(jar,"original",out/"original",mode="predict",release="p009",**common)
    run(jar,"predict",out/"native",**common)
    original=frame(out/"original/predictions.tsv");native=frame(out/"native/predictions.tsv")
    comparison=dict(pinned_numeric_core_vs_packaged_original=delta(raw,original),pinned_numeric_core_vs_native=delta(raw,native),
                    packaged_original_vs_native=delta(original,native))
    age={};m=frame(src/"cell-metadata.tsv");reg=model(stage,slug.replace("-"," "))[1]
    expected=frame(src/"direct-assembled.tsv.gz")
    for nick,source in [("native",native),("original",original)]:
        run(jar,"assemble-clock-input",out/(nick+"-assembled"),measured=src/"spatial.tsv.gz",predictions=out/nick/"predictions.tsv",genes=src/"clock-genes.txt")
        actual=frame(out/(nick+"-assembled")/"clock-input.tsv")
        rebuilt=pd.concat([shared,source],axis=1)[list(ref)].clip(lower=0)
        assert np.allclose(rebuilt,actual,rtol=0,atol=1e-12,equal_nan=True)
        age[nick]=reg.predict(actual);comparison[nick+"_vs_own_independent_assembly"]=delta(actual,rebuilt)
    age["paper_numeric_core"]=reg.predict(expected)
    ages=pd.DataFrame(age,index=expected.index);tab(ages,out/"clock-ages.tsv.gz")
    diffs={k:old_contrast(ages[k],m) for k in ages}
    for k in ages:
        if k!="paper_numeric_core":
            comparison[k+"_vs_direct_clock_age_max_abs_months"]=float(np.max(np.abs(ages[k]-ages.paper_numeric_core)))
    held=(src/"held-out.txt").read_text().splitlines()
    # Report held-out performance separately from the unknown expression of the 225 absent genes.
    # Select a fixed three-gene panel using the first, middle and last shared gene in alphabetical order.
    held_common={**common,"genes":src/"held-out.txt"}
    run(jar,"leave-one-out",out/"native-held",**held_common)
    run(jar,"original",out/"original-held",mode="leave-one-out",release="p009",**held_common)
    run(jar,"evaluate",out/"evaluated",measured=src/"spatial.tsv.gz",predictions=out/"native-held/predictions.tsv")
    native_h=frame(out/"native-held/predictions.tsv");orig_h=frame(out/"original-held/predictions.tsv")
    sys.path.insert(0,str(stage/"refs/source"));from SpaGE.main import SpaGE
    oracle=pd.DataFrame(index=shared.index)
    for g in held:
        restore_state(src/"rng-state.json")
        oracle[g]=SpaGE(shared.drop(columns=g),ref,15,genes_to_predict=[g])[g].to_numpy()
    tab(oracle,out/"direct-held.tsv")
    held_scores={g:{"observed_vs_native_spearman":float(spearmanr(shared[g],native_h[g]).statistic),
                    "observed_vs_original_spearman":float(spearmanr(shared[g],orig_h[g]).statistic),
                    "observed_vs_direct_spearman":float(spearmanr(shared[g],oracle[g]).statistic)} for g in held}
    result=dict(status="PASS",cell_type=slug,jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(),
                preparation=json.loads((src/"preparation.json").read_bytes()),missing_gene_comparison=comparison,
                held_out_comparisons={"direct_vs_original":delta(oracle,orig_h),"direct_vs_native":delta(oracle,native_h),"held_genes":held_scores},
                old_lps_versus_aging=diffs,scope="Actual released Allen query cells and observed P009 training counts. Direct fit uses the documented numerical Python dependency versions. Java and original adapters receive the identical serialized source RNG state. Held-out genes measure predictive accuracy only for those observed features.")
    if slug=="OPC":
        result["reported_old_lps_minus_control"]=[4.56,3.69,5.15]
    (out/"comparison.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("slug",choices=["OPC","T-cell"]);p.add_argument("jar",type=Path);p.add_argument("--name",default="qualified")
    a=p.parse_args();test(a.stage.resolve(),a.slug,a.jar.resolve(),a.name)
