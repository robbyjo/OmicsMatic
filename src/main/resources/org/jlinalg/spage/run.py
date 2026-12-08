"""Call the pinned unmodified SpaGE function and audit its returned neighbor support."""
import argparse
import csv
import gzip
import hashlib
import importlib.metadata
import json
import math
import sys
import traceback
import warnings
from pathlib import Path

PIN={"upstream":("edd0fb7086eca791c6589020893eb4f034b195c7","32030e441e37a5075c2682cf8b5074e9c2fc094818a4ad9b9352bfb27a253f3b"),
     "p009":("7533cbf2275c3049561e8a17b9f7866e0e324743","21c0c9f360f210ece08a22b6585ab05267228629d9c0786d104c419905763054")}
CORE={"principal_vectors.py":"47f857a5d502782bc5e033091caee6c40b424a113af9ff841f62e26183a4b8fd",
      "dimensionality_reduction.py":"47f5bb301685005d3854807f0cfc8a696c2988a8fdaebf75a97988bd60fe0e1c"}

class Invalid(Exception):
    pass

class Unavailable(Exception):
    pass

def random_state(path):
    import numpy as np
    try:
        with open(path,encoding="utf-8-sig") as f:state=json.load(f)
        keys=state["keys"];pos=state["pos"];cached=state["cached_gaussian"];has=state["has_gauss"]
        if not (state["bit_generator"]=="MT19937" and isinstance(keys,list) and len(keys)==624
                and all(type(k) is int and 0<=k<=4294967295 for k in keys)
                and type(pos) is int and 0<=pos<=624 and type(has) is int and has in (0,1)
                and type(cached) in (float,int) and math.isfinite(cached)):
            raise ValueError
        return ("MT19937",np.asarray(keys,dtype=np.uint32),pos,has,float(cached))
    except (KeyError,ValueError,TypeError,OverflowError) as e:
        raise Invalid("Use a NumPy MT19937 --rng-state JSON with 624 unsigned 32-bit keys, pos 0..624, has_gauss 0/1 and finite cached_gaussian") from e

def opening(path):
    return gzip.open(path,"rt",encoding="utf-8-sig",newline="") if str(path).endswith(".gz") else open(path,encoding="utf-8-sig",newline="")

def matrix(path):
    import pandas as pd
    import numpy as np
    with opening(path) as f:
        header=next(csv.reader(f,delimiter="\t"),[])
    if len(header)<2 or any(not h.strip() for h in header) or len(set(header))!=len(header):
        raise Invalid("Use a leading cell_id column and unique nonblank gene headers")
    with warnings.catch_warnings():
        warnings.simplefilter("error",pd.errors.ParserWarning)
        table=pd.read_csv(path,sep="\t",index_col=False,dtype={header[0]:str},keep_default_na=False,encoding="utf-8-sig")
    table=table.set_index(header[0])
    if not len(table) or not table.index.is_unique or any(not str(i).strip() for i in table.index):
        raise Invalid("Each input needs at least one row and unique nonempty cell IDs")
    try:table=table.astype("float64")
    except (ValueError,TypeError):raise Invalid("Expression entries must be finite numeric values in both input matrices")
    if not np.isfinite(table.to_numpy()).all():
        raise Invalid("Missing or infinite expression is unsupported. Supply complete normalized expression")
    return table

def run(a):
    checks={**CORE,"main.py":PIN[a.release][1]}
    for name,digest in checks.items():
        source=Path(a.source)/"SpaGE"/name
        if not source.is_file() or hashlib.sha256(source.read_bytes()).hexdigest()!=digest:
            raise Unavailable("Restore the three original SpaGE modules for --release "+a.release+" at commit "+PIN[a.release][0]+" and correct --source")
    sys.path.insert(0,str(Path(a.source).resolve()))
    from SpaGE.main import SpaGE
    import numpy as np
    import pandas as pd
    from scipy.stats import spearmanr
    spatial=matrix(a.spatial)
    reference=matrix(a.reference)
    if len(reference)<50:raise Invalid("The original predictor requires at least 50 reference cells for its fixed neighbor count")
    shared=sorted(set(reference.columns)&set(spatial.columns))
    if a.genes:
        with opening(a.genes) as f:targets=[line.rstrip("\r\n") for line in f if line.strip()]
    else:
        targets=shared if a.mode=="leave-one-out" else sorted(set(reference.columns)-set(spatial.columns))
    if not targets or len(targets)!=len(set(targets)) or set(targets)-set(reference.columns):
        raise Invalid("Select distinct reference gene symbols, one per line, with at least one target")
    if a.mode=="leave-one-out" and set(targets)-set(shared):
        raise Invalid("Leave-one-out requires each requested gene in both matrices")
    state=random_state(a.rng_state) if a.rng_state else None
    notes=[];metrics=[];profiles=[]
    if a.mode=="predict" and set(targets)&set(shared):
        notes.append("Some prediction targets were also used to align the matrices. Use --mode leave-one-out to assess held-out accuracy.")
    jobs=[[g] for g in targets] if a.mode=="leave-one-out" else [targets]
    out=pd.DataFrame(index=spatial.index,columns=targets,dtype=float)
    original=out.copy()
    trouble=False
    mode_seen=0
    with open("diagnostics.tsv","w",newline="") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(["fit","cell_id","neighbors_below_one","sum_distance","status"])
        for selected in jobs:
            fit=selected[0] if a.mode=="leave-one-out" else "predict"
            training=spatial.drop(columns=selected) if a.mode=="leave-one-out" else spatial
            common=sorted(set(shared)&set(training.columns))
            if a.n_pv>min(len(training),len(reference),len(common)):
                raise Invalid("The requested --n-pv exceeds the available shared genes or cells after holding out the target. Reduce --n-pv")
            if (reference[common].max()==reference[common].min()).any() or (training[common].max()==training[common].min()).any():
                raise Invalid("A shared alignment gene is constant in one matrix and gives an undefined z-score. Remove constant alignment genes or change the target set")
            observed={}
            # Inspect the pinned function's own already-computed distances and
            # retained principal-vector count, without replacing any estimator.
            def capture(frame,event,arg):
                if event=="call":
                    if frame.f_code is not SpaGE.__code__:return None
                    frame.f_trace_lines=False
                    return capture
                if event=="return" and "distances" in frame.f_locals:
                    observed["distances"]=frame.f_locals["distances"]
                    observed["pv"]=int(frame.f_locals["Effective_n_pv"])
                return capture
            if state is None:np.random.seed(a.seed)
            else:np.random.set_state(state)
            prev=sys.gettrace()
            try:
                sys.settrace(capture)
                raw=SpaGE(training,reference,a.n_pv,selected)
            finally:
                sys.settrace(prev)
            if raw.shape!=(len(spatial),len(selected)) or list(raw.columns)!=selected:
                raise Invalid("Upstream returned a mismatched expression matrix. Inspect caller.log")
            distances=observed["distances"];n_valid=0
            if observed["pv"]==0:raise Invalid("No principal vector passed the source cosine threshold of 0.3. Recheck shared genes or --n-pv")
            original.loc[:,selected]=raw.to_numpy()
            out.loc[:,selected]=raw.to_numpy()
            for i,cell in enumerate(spatial.index):
                values=distances[i][distances[i]<1]
                count=len(values);total=float(values.sum());status="supported"
                if count==0:status="no-neighbors"
                elif count==1:status="one-neighbor"
                elif total==0:status="zero-distance-sum"
                elif not np.isfinite(raw.iloc[i].to_numpy()).all():status="nonfinite-output"
                writer.writerow((fit,cell,count,total,status))
                if status=="supported":n_valid+=1
                else:out.loc[cell,selected]=np.nan;trouble=True
            if n_valid==0:raise Invalid("No spatial cell had a defined prediction for this fit. Recheck expression normalization, shared features, and --n-pv")
            profiles.append((fit,len(common),a.n_pv,observed["pv"],len(spatial),n_valid))
            if a.mode=="leave-one-out":
                valid=out[fit].notna()
                obs=spatial.loc[valid,fit]
                pred=out.loc[valid,fit]
                corr=float(spearmanr(obs,pred)[0]) if len(obs)>1 and obs.nunique()>1 and pred.nunique()>1 else float("nan")
                if not np.isfinite(corr):mode_seen+=1
                metrics.append((fit,len(obs),corr))
    if trouble:
        notes.append("Some cells had undefined original neighbor support or nonfinite predictions. See diagnostics.tsv, predictions.tsv (NA) and original-predictions.tsv for the literal source values.")
        original.to_csv("original-predictions.tsv",sep="\t",index_label="cell_id",na_rep="NA")
    if mode_seen:notes.append(f"Spearman correlation was undefined for {mode_seen} held-out targets. Check pair counts and ties in metrics.tsv.")
    out.to_csv("predictions.tsv",sep="\t",index_label="cell_id",na_rep="NA")
    pd.DataFrame(profiles,columns=["fit","common_genes","requested_pv","retained_pv","spatial_cells","supported_cells"]).to_csv("run-summary.tsv",sep="\t",index=False)
    if metrics:pd.DataFrame(metrics,columns=["gene","n","spearman"]).to_csv("metrics.tsv",sep="\t",index=False,na_rep="NA")
    with open("runtime.tsv","w") as f:
        f.write("component\tversion\nSpaGE\t"+PIN[a.release][0]+"\n")
        for n in ("numpy","scipy","pandas","scikit-learn"):
            f.write(n+"\t"+importlib.metadata.version(n)+"\n")
    Path("warnings.txt").write_text("\n".join(notes))

if __name__=="__main__":
    p=argparse.ArgumentParser()
    for k in ("spatial","reference","genes","mode","release","source","rng-state"):p.add_argument("--"+k)
    p.add_argument("--seed",type=int);p.add_argument("--n-pv",type=int)
    try:run(p.parse_args())
    except (Unavailable,ImportError) as e:
        traceback.print_exc()
        Path("diagnosis.txt").write_text(str(e) if isinstance(e,Unavailable) else "Install NumPy, SciPy, pandas and scikit-learn in the selected Python environment and retry with --python")
        sys.exit(3)
    except Exception as e:
        traceback.print_exc()
        Path("diagnosis.txt").write_text(str(e) if isinstance(e,Invalid) else "Upstream SpaGE failed. Inspect caller.log for the original numerical error, check finite normalized expression, nonconstant common genes and the selected number of PVs")
        sys.exit(2)
