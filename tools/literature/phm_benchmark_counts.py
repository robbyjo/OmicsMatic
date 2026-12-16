"""Check preparation of raw R021 counts, including normalization against the complete feature set."""
import argparse
import csv
import gzip
import json
import subprocess
from pathlib import Path

import h5py
import numpy as np
from scipy import io, sparse


def main(a):
    out=a.output.resolve()
    out.mkdir(parents=True,exist_ok=False)
    with h5py.File(a.h5ad) as atlas:
        raw=atlas["layers/raw_count"]
        assert raw.attrs["encoding-type"] == "csr_matrix"
        shape=tuple(raw.attrs["shape"])
        rows=np.rint(np.linspace(0,shape[0]-1,512)).astype(int)
        names=atlas["var/_index"].asstr()[:]
        ids=atlas["obs/_index"].asstr()[:][rows]
        obs=atlas["obs/celltype"]; labels=obs["categories"].asstr()[:][obs["codes"][:][rows]]
        ptr=raw["indptr"][:]
        sub=[]
        for i in rows:
            lo,hi=ptr[i:i+2]
            v=raw["data"][lo:hi]
            assert np.all(v>=0) and np.all(v==np.floor(v))
            sub.append(sparse.csr_matrix((v.astype(np.float64),raw["indices"][lo:hi],np.array([0,hi-lo])),shape=(1,shape[1])))
        m=sparse.vstack(sub,format="csr")
    with (out/"features.txt").open("w") as f:f.writelines(g+"\n" for g in names)
    with gzip.open(out/"cells.tsv.gz","wt") as f:
        f.write("cell_id\tcell_type\n")
        for i,g in zip(ids,labels):f.write(f"{i}\t{g}\n")
    with gzip.open(out/"counts.mtx.gz","wb") as f:io.mmwrite(f,m.transpose().tocoo(),field="integer")
    sums=np.asarray(m.sum(axis=1)).ravel();target=float(np.median(sums[sums>0]))
    m=m.multiply(np.divide(target,sums,out=np.zeros_like(sums),where=sums>0)[:,None]).tocsr()
    m.data=np.log1p(m.data)
    idx={g:i for i,g in enumerate(names)}
    groups=sorted(set(labels)); means=np.column_stack([np.asarray(m[labels==g].mean(axis=0)).ravel() for g in groups])
    mean_baseline=means.mean(axis=1)
    cmd=["java","-Xmx2g","-jar",str(a.jar.resolve()),"phm","prepare-expression","--units","counts","--min-cells","5",
         "--matrix",str(out/"counts.mtx.gz"),"--genes",str(out/"features.txt"),"--cells",str(out/"cells.tsv.gz"),
         "--tss",str(a.tss.resolve()),"--out",str(out/"packaged")]
    p=subprocess.run(cmd,cwd=out,capture_output=True,text=True)
    if p.returncode:raise RuntimeError(p.stderr[-1000:])
    with (out/"packaged/features.tsv").open() as f:res=list(csv.DictReader(f,delimiter="\t"))
    with a.tss.open() as f:sites=list(csv.DictReader(f,delimiter="\t"))
    counts=np.asarray((m>0).sum(axis=0)).ravel()
    expect=[];positions=set()
    for r in sorted(sites,key=lambda r:(int(r["chrom"]),int(r["tss"]))):
        g=r["feature"];pos=(r["chrom"],r["tss"])
        if g in idx and counts[idx[g]]>=5 and pos not in positions:
            expect.append(g);positions.add(pos)
    assert [r["feature"] for r in res]==expect and len(res)>0
    error=max(max(abs(float(r[c])-means[idx[r["feature"]],j]) for j,c in enumerate(groups)) for r in res)
    base_error=max(abs(float(r["baseline"])-mean_baseline[idx[r["feature"]]]) for r in res)
    assert max(error,base_error)<1e-12
    result=dict(cells=len(ids),genes=len(names),mean_features=len(res),cell_types=len(groups),normalization_target=target,
                max_expression_error=float(error),max_baseline_error=float(base_error),min_cells=5)
    (out/"comparison.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ["h5ad","tss","jar","output"]:p.add_argument(n,type=Path)
    main(p.parse_args())
