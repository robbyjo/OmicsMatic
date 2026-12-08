"""Replay the tutorial's successive data-view updates separately from independent holdouts."""
from pathlib import Path
import hashlib
import json
import re
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from SpaGE.main import SpaGE

def main(d):
    t=d/"tutorial";sp=pd.read_csv(t/"spatial.tsv.gz",sep="\t",index_col=0).T
    ref=pd.read_csv(t/"reference.tsv.gz",sep="\t",index_col=0)
    computed=[]
    for gene in (t/"held.txt").read_text().split():
        np.random.seed(0)
        pred=SpaGE(sp.T.drop(gene,axis=1),ref,n_pv=30,genes_to_predict=[gene])
        rho=spearmanr(sp.T[gene],pred[gene])[0]
        before=sp.loc[gene].to_numpy().copy()
        cmap=sp.T[gene]
        cmap[cmap>np.percentile(cmap,99)]=np.percentile(cmap,99)
        changes=np.count_nonzero(sp.loc[gene].to_numpy()!=before)
        cmap=pred[gene]
        cmap[cmap>np.percentile(cmap,99)]=np.percentile(cmap,99)
        computed.append((gene,rho,changes))
    pd.DataFrame(computed,columns=["gene","rho","measured_values_clipped_after_fit"]).to_csv(t/"notebook-order.tsv",sep="\t",index=False)
    source=d/"source/SpaGE_Tutorial.ipynb"
    notebook=json.loads(source.read_text())
    printed={}
    for cell in notebook["cells"]:
        for output in cell.get("outputs",[]):
            for line in output.get("text",[]):
                match=re.fullmatch(r"(Lamp5|Kcnip2|Rorb|Tbr1|Syt6)\s+(0\.\d+)\s*",line)
                if match:printed[match[1]]=float(match[2])
    independent=pd.read_csv(d/"direct/upstream-30-full-leave-one-out/metrics.tsv",sep="\t").set_index("gene")
    assert len(printed)==len(computed)==5
    profiles={}
    for gene,rho,n in computed:
        assert round(rho,6)==printed[gene] and int(n)>0
        profiles[gene]=dict(printed=printed[gene],notebook_sequence=rho,independent=float(independent.loc[gene,"spearman"]),values_clipped=int(n))
    (d/"ORIGINAL-TUTORIAL.json").write_text(json.dumps(dict(status="PASS",genome="mouse",notebook="SpaGE_Tutorial.ipynb",
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),data_doi="10.5281/zenodo.3967291",
        spatial_cells=len(sp.columns),rna_cells=len(ref),source_requested_pvs=30,genes=profiles,
        explanation="The plotting view clips the measured gene at its 99th percentile after each fit; subsequent alignments see that change. The packaged independent holdouts reload the original matrix."),indent=2)+"\n")
if __name__=="__main__":main(Path(sys.argv[1]))
