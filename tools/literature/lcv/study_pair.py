"""Build independent, SNP-keyed directional LCV inputs from five public GWASs."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

TRAITS=["GORD","GSD","IBS","PUD"]


def read(path):
    return pd.read_csv(path,sep="\t",float_precision="round_trip")


def run(stage,trait):
    a=stage/"analysis"; result=a/"pairs"; result.mkdir(exist_ok=True)
    base=read(a/"ld.tsv.gz").merge(read(a/"MDD2025.munged.tsv.gz"),on="SNP",validate="1:1").rename(columns={"Z":"Z1"})
    complement={"A":"T","T":"A","G":"C","C":"G"}
    def match(df,name):
        inp=read(a/(name+".munged.tsv.gz")).rename(columns={"A1":"B1","A2":"B2","Z":"Z2"})
        d=df.merge(inp,on="SNP",validate="1:1")
        direct=(d.A1==d.B1)&(d.A2==d.B2)
        swap=(d.A1==d.B2)&(d.A2==d.B1)
        c1=d.B1.map(complement);c2=d.B2.map(complement)
        strand=(d.A1==c1)&(d.A2==c2);both=(d.A1==c2)&(d.A2==c1)
        same=direct|strand;flip=swap|both;assert not (same&flip).any()
        n=dict(overlapping=len(d),direct=int(direct.sum()),swap=int(swap.sum()),strand=int(strand.sum()),strand_and_swap=int(both.sum()),mismatch=int((~(same|flip)).sum()))
        d.loc[flip,"Z2"] *= -1
        return d.loc[same|flip].drop(columns=["B1","B2"]).rename(columns={"Z2":name}),n
    def emit(d,name):
        f=result/(name+".tsv.gz")
        d[["CHR","BP","SNP","L2","Z1","Z2"]].to_csv(f,sep="\t",float_format="%.17g",index=False,compression={"method":"gzip","compresslevel":1})
    if trait in TRAITS:
        d,counts=match(base,trait); d.rename(columns={trait:"Z2"},inplace=True);emit(d,trait)
        (result/(trait+".json")).write_text(json.dumps(dict(status="PASS",counts=counts,input_rows=len(d),trait1="MDD2025 EUR excl 23andMe",trait2=trait),indent=2)+"\n")
        return
    d=base;ns={}
    for name in TRAITS:d,ns[name]=match(d,name)
    zs=d[TRAITS].to_numpy();ld=d.L2.to_numpy(); weights=1/np.maximum(1,ld)
    # An LD-dependent null accounts for overlapping GI input participants; estimate the cross-Z
    # intercept from low-association SNPs as a sensitivity. Overall scale cancels in RunLCV.
    corr=np.eye(4)
    for i in range(4):
        for j in range(i+1,4):
            usable=(zs[:,i]**2<30)&(zs[:,j]**2<30)
            X=np.column_stack([np.ones(usable.sum()),ld[usable]])
            w=weights[usable]**2
            corr[i,j]=corr[j,i]=np.linalg.solve(X.T@(X*w[:,None]),X.T@(zs[usable,i]*zs[usable,j]*w))[0]
    assert np.isfinite(corr).all() and np.linalg.eigvalsh(corr).min()>0
    source=json.loads((stage/"STUDY-PUBLISHED.json").read_bytes())
    for name,vec in [("GI-loading-weighted",[source["standardized_loadings"][v] for v in TRAITS]),("GI-equal-weighted",[1.0]*4)]:
        w=np.array(vec);denom=float(np.sqrt(w@corr@w));d["Z2"]=zs@w/denom;emit(d,name)
        (result/(name+".json")).write_text(json.dumps(dict(status="PASS",input_rows=len(d),order=TRAITS,weights=vec,
            correlation_intercepts=corr.tolist(),normalization=denom,sequential_join=ns,
            scope="Correlation-normalized signed-Z composite using the 4 actual constituent studies. This is not the authors' per-SNP DWLS GenomicSEM factor, and the MDD source also differs."),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("trait",choices=TRAITS+["composites"]);a=p.parse_args();run(a.stage,a.trait)
