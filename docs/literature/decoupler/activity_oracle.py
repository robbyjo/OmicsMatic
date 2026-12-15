"""Write deterministic activity inputs and compare signed statistics against independent least squares."""
import json
import sys
import warnings
from pathlib import Path

import decoupler as dc
import numpy as np
import pandas as pd
from scipy.stats import t

root = Path(sys.argv[1])
root.mkdir()
features = ["F","A","G","B","C","D","never","E"]
data = pd.DataFrame([[3,1,6,2,0,3,0,2],[0,2,0,1,3,5,0,2],
                     [2,5,4,3,2,4,0,5],[0]*8],
                    index=["program-C","001","NA","all-zero"],columns=features)
net = pd.DataFrame([("P2","A",1),("P2","D",-2),("P2","C",3),("P1","E",2),
                    ("P1","B",-1),("P1","A",.4),("P2","missing",5),("excluded","A",1)],
                   columns=["source","interaction","weight"])
data.to_csv(root/"matrix.tsv",sep="\t",index_label="observation")
net.to_csv(root/"network.tsv",sep="\t",index=False)
net.to_csv(root/"network.tsv.gz",sep="\t",index=False,compression={"method":"gzip","mtime":0})
summary = {}
good = sorted(set(features)-{"never"})
design = net[net.source.isin(["P1","P2"])].pivot(index="interaction",columns="source",values="weight")
design = design.reindex(good).fillna(0)
for op, method in [("ulm",dc.run_ulm),("mlm",dc.run_mlm)]:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        scores,pvals = method(data,net,target="interaction",min_n=3,batch_size=2,use_raw=False)
    scores.to_csv(root/(op+"-estimates.tsv"),sep="\t",index_label="observation",float_format="%.17g")
    pvals.to_csv(root/(op+"-pvalues.tsv"),sep="\t",index_label="observation",float_format="%.17g")
    pair = []
    for sid in scores.index:
        y = data.loc[sid,good].values.astype(float)
        for pathway in scores:
            sel = [pathway] if op=="ulm" else list(scores.columns)
            x = np.column_stack([np.ones(len(good)),design[sel].to_numpy()])
            beta,nss,rnk,_ = np.linalg.lstsq(x,y,rcond=None)
            assert rnk == x.shape[1]
            df = len(y) - rnk
            s2 = ((y-x@beta)**2).sum()/df
            se = np.sqrt(s2*np.diag(np.linalg.inv(x.T@x)))
            j=sel.index(pathway)+1
            stat = beta[j]/se[j]
            p = 2*t.sf(abs(stat),df)
            pair.append([abs(stat-scores.loc[sid,pathway]),abs(p-pvals.loc[sid,pathway])])
    delta = np.max(pair,axis=0)
    summary[op]={"observations":list(scores.index),"sources":list(scores.columns),
                 "cells":len(pair),"ols_max_abs_estimate":delta[0],"ols_max_abs_pvalue":delta[1]}
    assert delta[0]<5e-5 and delta[1]<5e-5,summary
(root/"ols-summary.json").write_text(json.dumps(summary,indent=2)+"\n")
