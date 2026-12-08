"""Independently run unmodified SpaGE on the authors' normal and leave-one-gene-out tasks."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

def execute(root,release,pv,subset,mode):
    src=Path.home()/".local/opt/omicsmatic/spage"/release
    sys.path.insert(0,str(src))
    from SpaGE.main import SpaGE
    inp=root/"tutorial";prefix="small-" if subset else ""
    sp=pd.read_csv(inp/(prefix+"spatial.tsv.gz"),sep="\t",index_col=0)
    ref=pd.read_csv(inp/(prefix+"reference.tsv.gz"),sep="\t",index_col=0)
    name=release+"-"+str(pv)+"-"+("small" if subset else "full")+"-"+mode
    out=root/"direct"/name;out.mkdir(parents=True,exist_ok=True)
    if mode=="predict":
        targets=(inp/"novel.txt").read_text().split()
        np.random.seed(0)
        predictions=SpaGE(sp,ref,pv,targets)
        predictions.index=sp.index
    else:
        targets=(inp/"held.txt").read_text().split()
        predictions=pd.DataFrame(index=sp.index,columns=targets,dtype=float)
        correlations=[]
        for gene in targets:
            np.random.seed(0)
            pred=SpaGE(sp.drop(columns=gene),ref,pv,[gene])
            predictions[gene]=pred[gene].to_numpy()
            correlations.append((gene,len(sp),spearmanr(sp[gene],predictions[gene])[0]))
        pd.DataFrame(correlations,columns=["gene","n","spearman"]).to_csv(out/"metrics.tsv",sep="\t",index=False)
    predictions.to_csv(out/"predictions.tsv",sep="\t",index_label="cell_id")
if __name__=="__main__":
    d,release,pv,subset,mode=sys.argv[1:]
    execute(Path(d),release,int(pv),subset=="small",mode)
