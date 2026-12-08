"""Construct descriptive receiver contrasts from a public healthy-donor PBMC count matrix."""
from pathlib import Path
import argparse, hashlib, json
import h5py
import numpy as np
from scipy.sparse import csr_matrix,diags
def main(root):
    source=root/"refs/pbmc3k.h5ad"
    digest=hashlib.md5()
    with source.open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""):digest.update(chunk)
    assert digest.hexdigest()=="b80deb0997f96b45d06f19c694e46243"
    with h5py.File(source) as f:
        raw=f["layers/raw"]
        matrix=csr_matrix((raw["data"][:],raw["indices"][:],raw["indptr"][:]),shape=tuple(raw.attrs["shape"]))
        genes=np.array([x.decode() for x in f["var/gene_names"][:]])
        group=f["obs/louvain_cell_types"]; names=group["categories"].asstr()[:][group["codes"][:]]
    assert matrix.shape==(2638,11505) and len(set(genes))==len(genes)
    normalized=(diags(10000/np.asarray(matrix.sum(axis=1)).ravel())@matrix).tocsr()
    normalized.data=np.log1p(normalized.data)
    d=root/"input";d.mkdir(exist_ok=True)
    profiles=[("monocytes","B cells","CD14+ Monocytes","FCGR3A+ Monocytes"),
              ("t-cells","CD14+ Monocytes","CD4 T cells","CD8 T cells")]
    for name,sender,receiver,comparison in profiles:
        p=d/name;p.mkdir(exist_ok=True)
        detail=[]
        for label in [sender,receiver,comparison]:
            inds=names==label
            detected=np.array((matrix[inds]>0).sum(axis=0)).ravel()
            mean=np.asarray(normalized[inds].mean(axis=0)).ravel()
            detail.append((detected,int(inds.sum()),mean))
        sel=[g for g,x in zip(genes,detail[0][0]) if x>=.1*detail[0][1]]
        bg=[g for g,x in zip(genes,detail[1][0]) if x>=.1*detail[1][1]]
        eligible=np.logical_and(detail[1][0]>=.1*detail[1][1],detail[1][2]>detail[2][2])
        ix=np.flatnonzero(eligible)
        top=ix[np.lexsort((genes[ix],-(detail[1][2]-detail[2][2])[ix]))[:150]]
        for file,vals in [("sender-expressed.txt",sel),("background.txt",bg),("geneset.txt",genes[top])]:
            (p/file).write_text("\n".join(vals)+"\n")
        with (p/"measured-expression.tsv").open("w") as f:
            print("gene","sender_detected_cells","receiver_detected_cells","comparator_detected_cells","sender_mean","receiver_mean","comparator_mean",sep="\t",file=f)
            for i,g in enumerate(genes):print(g,*[int(z[0][i]) for z in detail],*[float(z[2][i]) for z in detail],sep="\t",file=f)
        (p/"design.json").write_text(json.dumps(dict(sender=sender,receiver=receiver,comparator=comparison,cells=[v[1] for v in detail],
            positives=len(top),measured_genes=len(genes),background=len(bg),sender_expressed=len(sel)),indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);main(p.parse_args().root.resolve())
