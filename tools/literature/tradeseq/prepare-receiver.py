"""Project a fixed set of spots and genes from COMMOT's published mouse-brain PSAP data."""
import hashlib
import json
from pathlib import Path
import shutil
import zipfile
import h5py
import numpy as np
from scipy.io import mmwrite
from scipy.sparse import csr_matrix

archive = Path("visium-mouse-brain.zip")
with archive.open("rb") as f:
    assert hashlib.file_digest(f,"md5").hexdigest()=="17b161cfa13f3e5af189eb32d05adaec"
name = "adata_filteredcellchat_dis1000.h5ad"
with zipfile.ZipFile(archive) as z:
    with z.open("visium-mouse-brain/data/"+name) as source, open(name,"wb") as target:
        shutil.copyfileobj(source,target)
out=Path("receiver")
out.mkdir()
with h5py.File(name) as h:
    raw=h["raw/X"]
    x=csr_matrix((raw["data"][:],raw["indices"][:],raw["indptr"][:]),shape=tuple(raw.attrs["shape"]))
    assert np.all(np.isfinite(x.data)) and np.all(x.data>=0) and np.all(x.data==np.floor(x.data))
    cells=h["obs/_index"].asstr()[:]
    genes=h["raw/var/_index"].asstr()[:]
    r=h["obsm/commot-cellchat-sum-receiver"]
    assert np.array_equal(r[r.attrs["_index"]].asstr()[:],cells)
    scores=r["r-PSAP"][:]
    if scores.ndim!=1: scores=scores.reshape(-1)
    positions=np.arange(0,len(cells),5)
    totals=np.asarray(x[positions].sum(axis=0)).ravel()
    active=np.argsort(-totals,kind="stable")[:160]
    genes=genes[active];cells=cells[positions];scores=scores[positions]
    assert len(set(genes))==len(genes) and len(set(cells))==len(cells) and np.all(np.isfinite(scores))
    mmwrite(out/"counts.mtx",x[positions][:,active].T.tocoo(),field="integer",symmetry="general")
    (out/"genes.txt").write_text("\n".join(genes)+"\n")
    (out/"cells.txt").write_text("\n".join(cells)+"\n")
    for filename,values in [("time.tsv",scores),("weights.tsv",np.ones(len(cells)))]:
        (out/filename).write_text("cell\tPSAP\n"+"".join(f"{c}\t{float(v):.17g}\n" for c,v in zip(cells,values)))
    print(json.dumps(dict(spots=len(cells),genes=len(genes),receiver="PSAP",available_spots=x.shape[0],
                     available_genes=x.shape[1],positive_receiver_scores=int(np.count_nonzero(scores>0)))))
