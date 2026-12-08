"""Prepare the original osmFISH/Allen SSp mouse tutorial from the licensed Zenodo archive."""
import hashlib
from pathlib import Path
import shutil
import sys
import zipfile
import h5py
import numpy as np
import pandas as pd

HELD=["Lamp5","Kcnip2","Rorb","Tbr1","Syt6"]
NOVEL=["Cux2","Tmem215","Pvrl3","Wfs1","Adam33","Rspo1","Tesc","Tox","Foxp2","Tle4"]
REGIONS=["Layer 2-3 lateral","Layer 2-3 medial","Layer 3-4","Layer 4","Layer 5","Layer 6","Pia Layer 1"]

def strings(x):
    return [i.decode() if isinstance(i,bytes) else str(i) for i in x]

def member(archive,name,dest):
    matches=[x for x in archive.namelist() if x.endswith("/"+name)]
    assert len(matches)==1
    with archive.open(matches[0]) as src,dest.open("wb") as target:shutil.copyfileobj(src,target)
    return dest

def reduced_panel(frame,common,n):
    indices=np.linspace(0,len(frame)-1,n).astype(int)
    sample=frame.iloc[indices].copy()
    for gene in sample[common].columns[sample[common].nunique()==1]:
        candidates=frame[frame[gene]!=sample[gene].iloc[0]]
        replaced=False
        for new_id,row in candidates.iterrows():
            if new_id in sample.index:continue
            for j in range(len(sample)):
                updated=pd.concat([sample.drop(index=sample.index[j]),row.to_frame().T])
                if (updated[common].nunique()>1).sum()>(sample[common].nunique()>1).sum():
                    sample=updated;replaced=True;break
            if replaced:break
        assert replaced
    assert (sample[common].nunique()>1).all()
    sample.index.name="cell_id"
    return sample

def main(d):
    out=d/"tutorial";out.mkdir(exist_ok=True)
    archive=d/"SpaGE-Datasets.zip"
    md5=hashlib.md5()
    with archive.open("rb") as f:
        for block in iter(lambda:f.read(4<<20),b""):md5.update(block)
    assert md5.hexdigest()=="891426762915829766dfafd341bf13c3"
    with zipfile.ZipFile(archive) as z:
        loom=member(z,"osmFISH_SScortex_mouse_all_cells.loom",out/"osmFISH.loom")
        counts=member(z,"SSp_exons_matrix.csv",out/"SSp.csv")
    with h5py.File(loom,"r") as f:
        genes=strings(f["row_attrs/Gene"][:])
        group=strings(f["col_attrs/Region"][:])
        valid=f["col_attrs/Valid"][:]==1
        keep=np.flatnonzero(valid & np.isin(group,REGIONS))
        assert len(genes)==len(set(genes))
        data=f["matrix"][:][:,keep].astype(float)
        # The tutorial uses column ordinals. Keep the atlas cell identities where supplied.
        ids=strings(f["col_attrs/CellID"][:]) if "CellID" in f["col_attrs"] else [str(i) for i in range(len(valid))]
        sid=[ids[i] for i in keep]
    assert len(sid)==len(set(sid)) and np.all(data.sum(axis=0)>0)
    sp=pd.DataFrame(np.log1p(data/data.sum(axis=0)[None,:]*np.median(data.sum(axis=0))).T,index=sid,columns=genes)
    sp.index.name="cell_id"
    wanted=set(genes)|set(NOVEL)
    selected=[];totals=None;retained=0
    for chunk in pd.read_csv(counts,index_col=0,chunksize=256):
        chunk=chunk.loc[(chunk>0).sum(axis=1)>=10]
        retained+=len(chunk)
        totals=chunk.sum(axis=0) if totals is None else totals.add(chunk.sum(axis=0))
        selected.append(chunk.loc[chunk.index.isin(wanted)])
    x=pd.concat(selected); assert x.index.is_unique and totals.min()>0
    assert set(HELD+NOVEL)<=set(x.index)
    ref=np.log1p(x.div(totals,axis=1)*1e6).T
    ref.index.name="cell_id"
    sp.to_csv(out/"spatial.tsv.gz",sep="\t")
    ref.to_csv(out/"reference.tsv.gz",sep="\t")
    (out/"held.txt").write_text("\n".join(HELD)+"\n"); (out/"novel.txt").write_text("\n".join(NOVEL)+"\n")
    common=sp.columns.intersection(ref.columns)
    for k,frame in (("spatial",sp),("reference",ref)):
        # Independent source comparator for native algebra across nonconsecutive observations.
        limited=reduced_panel(frame,common,192 if k=="reference" else 96)
        limited.to_csv(out/("small-"+k+".tsv.gz"),sep="\t")
    print("Spatial and RNA cells",len(sp),len(ref),"shared",len(set(sp.columns)&set(ref.columns)),"retained RNA genes for library size",retained)
if __name__=="__main__":main(Path(sys.argv[1]))
