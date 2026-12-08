"""Run original SpaGE on held-out mouse genes and compute the publication's SciPy accuracy."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy import stats

PUBLISHED={"osmFISH_Zeisel":0.203,"osmFISH_AllenSSp":0.199,"osmFISH_AllenVISp":0.203,
           "STARmap_AllenVISp":0.125,"MERFISH_Moffit":0.275,"seqFISH_AllenVISp":0.154}
SEED=731


def take(axis,count):
    return np.arange(len(axis)) if len(axis)<=count else np.linspace(0,len(axis)-1,count,dtype=int)


def table(x,p):
    x.to_csv(p,sep="\t",index_label="cell_id",float_format="%.17g",compression={"method":"gzip","mtime":0})


def score(observed, predicted):
    return np.array([stats.spearmanr(observed[gene].to_numpy(),predicted[gene].to_numpy())[0] for gene in predicted])


def analyze(job):
    root,src,name,compact=job;sys.path.insert(0,str(src))
    from SpaGE.main import SpaGE
    design=root/"panels"/name
    out=root/("compact" if compact else "primary")/name;out.mkdir(parents=True,exist_ok=True)
    d=json.loads((design/"design.json").read_bytes())
    truth=pd.read_csv(design/"spatial.tsv.gz",sep="\t",index_col=0,float_precision="round_trip")
    rna=pd.read_csv(design/"rna.tsv.gz",sep="\t",index_col=0,float_precision="round_trip")
    targets=(design/"targets.txt").read_text().splitlines()
    if compact:
        # Keep sklearn's auto branch in deterministic full-SVD territory. Candidate genes and
        # rows were selected by fixed source order, independent of prediction performance.
        truth=truth.iloc[take(truth.index,215),take(truth.columns,151)]
        rna=rna.loc[:,truth.columns].iloc[take(rna.index,320)]
        common=[g for g in truth if truth[g].nunique()>1 and rna[g].nunique()>1]
        truth=truth[common];rna=rna[common]
        targets=list(np.asarray(common)[take(common,5)])
        table(truth,out/"spatial.tsv.gz");table(rna,out/"rna.tsv.gz")
        (out/"targets.txt").write_text("\n".join(targets)+"\n")
    npv=30 if name.startswith("osmFISH") else 50
    assert len(truth.columns)-1>=npv and tuple(truth.columns)==tuple(rna.columns)
    pred=pd.DataFrame(index=truth.index)
    for idx,g in enumerate(targets):
        np.random.seed(SEED+idx)
        result=SpaGE(truth.drop(columns=g),rna,npv,genes_to_predict=[g])
        assert list(result.columns)==[g] and len(result)==len(truth)
        pred[g]=result[g].to_numpy()
    before=int(pred.isna().to_numpy().sum())
    # Integration.py sets final per-cell NaN predictions to zero prior to the original
    # benchmark statistic. Retain the library's original unaltered predictions in all cases.
    table(pred,out/"direct.tsv.gz")
    author=pred.fillna(0)
    corr=score(truth,author)
    finite=corr[np.isfinite(corr)]
    assert len(finite)>0
    pd.DataFrame({"gene":targets,"spearman":corr}).to_csv(out/"scipy.tsv",sep="\t",index=False,float_format="%.17g")
    if before:table(author,out/"author-benchmark.tsv.gz")
    report=dict(name=name,scope="bounded full-SVD source control" if compact else d["scope"],source_published_median=PUBLISHED[name],
                spatial_cells=len(truth),rna_cells=len(rna),features=len(truth.columns),held_out_genes=len(pred.columns),n_pv=npv,
                upstream_nan_cells_before_authors_zero_step=before,finite_scipy_correlations=int(np.sum(np.isfinite(corr))),
                median=float(np.median(finite)),minimum=float(finite.min()),maximum=float(finite.max()),
                undefined_genes=int(len(corr)-len(finite)),
                near_published_median_at_three_decimals=bool(round(float(np.median(corr)),3)==PUBLISHED[name]) if d["scope"]=="complete paper-sized axes" and not compact else None,
                input_digests={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in (design/"spatial.tsv.gz",design/"rna.tsv.gz",design/"targets.txt")})
    (out/"source.json").write_text(json.dumps(report,indent=2)+"\n")
    print(name,"compact" if compact else "primary",len(targets),report["median"],flush=True)
    return report


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("source",type=Path)
    p.add_argument("--jobs",type=int,default=2);p.add_argument("--pairs",nargs="*",choices=list(PUBLISHED))
    args=p.parse_args()
    cases=[(args.root.resolve(),args.source.resolve(),n,c) for c in [True,False] for n in args.pairs or list(PUBLISHED)]
    with ProcessPoolExecutor(max_workers=args.jobs) as exe:list(exe.map(analyze,cases))
