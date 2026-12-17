"""Run with the tested CPU environment. Compare the packaged command to a separate original MULTIVI fit."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor

for key in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):
    os.environ[key]="1"
os.environ["CUDA_VISIBLE_DEVICES"]=""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def reference(rna,atac):
    import mudata
    import torch
    import scvi
    assert scvi.__version__=="1.4.0"
    torch.set_num_threads(1)
    scvi.settings.seed=13
    mdata=mudata.MuData({"rna":rna,"atac":atac})
    scvi.model.MULTIVI.setup_mudata(mdata,batch_key="batch",
        modalities={"batch_key":"rna","atac_layer":"atac","rna_layer":"rna"})
    model=scvi.model.MULTIVI(mdata,n_latent=4,fully_paired=True)
    model.train(max_epochs=2,batch_size=32,train_size=1.0,accelerator="cpu",devices=1,
                deterministic=True,early_stopping=False,enable_progress_bar=False)
    means=model.get_latent_representation(modality="joint",give_mean=True)
    _,variance=model.get_latent_representation(modality="joint",return_dist=True)
    return means,variance,model.history["train_loss"].to_numpy(dtype=float).ravel()


def read(p):
    with p.open(encoding="utf-8",newline="") as stream:
        return list(csv.reader(stream,delimiter="\t"))


def check(args,folder):
    rng=np.random.default_rng(334)
    n=80
    keys=[f"BC{i:05d}" for i in range(n)]
    groups=["B","A"]*(n//2)
    x=rng.poisson(2.0,(n,18)).astype("float32")
    y=rng.binomial(1,.25,(n,36)).astype("float32")
    x[:,0]+=1
    y[:,1]=1
    rna=ad.AnnData(sp.csr_matrix(x),obs=pd.DataFrame({"batch":pd.Categorical(groups)},index=keys),
                   var=pd.DataFrame(index=[f"gene{i}" for i in range(18)]))
    atac=ad.AnnData(sp.csr_matrix(y),obs=pd.DataFrame(index=keys),
                    var=pd.DataFrame(index=[f"peak{i}" for i in range(36)]))
    shuffle=rng.permutation(n)
    a=atac[shuffle].copy()
    a.write_h5ad(folder/"atac.h5ad")
    r=rna.copy()
    r.layers["counts"]=r.X.copy()
    r.X=np.log1p(x)
    r.write_h5ad(folder/"rna.h5ad")
    invalid=a.copy()
    invalid.X.data[5]=.25
    invalid.write_h5ad(folder/"invalid.h5ad")
    before=[sha(folder/name) for name in ("rna.h5ad","atac.h5ad")]
    def invoke(name,rc,alignment="by-id",other="atac.h5ad",layer="counts"):
        cmd=[args.java,"-jar",args.jar,"multivi","embed","--rna","rna.h5ad","--atac",other,
             "--rna-layer",layer,"--batch-key","batch","--python",sys.executable,
             "--seed","13","--epochs","2","--latent","4","--batch-size","32","--align",alignment,
             "--out",name,"--no-config","--no-log"]
        p=subprocess.run(cmd,cwd=folder,capture_output=True,timeout=750)
        if p.returncode!=rc:
            raise RuntimeError((name,p.returncode,(p.stdout+p.stderr)[-2200:]))
        out=folder/name
        assert json.loads((out/"analysis-status.json").read_text())["exit_code"]==rc
        assert (out/"WARNINGS.md").is_file()
        if rc:
            assert ("FAIL2" if rc==2 else "SKIP3") in (out/"WARNINGS.md").read_text()
            assert not list(out.glob("*.tsv"))
        return out
    with ThreadPoolExecutor(2) as pool:
        good=pool.submit(invoke,"matched",0)
        negatives=pool.submit(lambda: [invoke("order",2,alignment="ordered"),
                                       invoke("fractional",2,other="invalid.h5ad"),
                                       invoke("missing",3,layer="removed")])
        direct=reference(rna,atac)
        out=good.result()
        negatives.result()
    assert before==[sha(folder/name) for name in ("rna.h5ad","atac.h5ad")]
    meta=read(out/"cells.tsv")
    assert len(meta)==n+1
    for i,row in enumerate(meta[1:]):
        assert row[0]==keys[i]
        assert list(map(int,row[1:]))==[i+1,np.argsort(shuffle)[i]+1,np.count_nonzero(x[i]),np.count_nonzero(y[i])]
    errors={}
    for field,matrix in zip(("joint","variance"),direct[:2]):
        values=read(out/(field+".tsv"))
        assert [r[0] for r in values[1:]]==keys
        assert values[0]==["cell_id","z1","z2","z3","z4"]
        actual=np.asarray([r[1:] for r in values[1:]],dtype=float)
        assert actual.shape==matrix.shape==(80,4)
        np.testing.assert_allclose(actual,matrix,rtol=1e-6,atol=1e-7,equal_nan=False)
        errors[field]=float(np.max(np.abs(actual-matrix)))
    history=read(out/"history.tsv")
    assert [v[0] for v in history[1:]]==["1","2"]
    loss=np.array([float(v[1]) for v in history[1:]])
    np.testing.assert_allclose(loss,direct[2],rtol=1e-6,atol=1e-7,equal_nan=False)
    errors["loss"]=float(np.max(np.abs(loss-direct[2])))
    return dict(jar_sha256=sha(args.jar),versions=dict(read(out/"versions.tsv")[1:]),
                synthetic=dict(cells=n,genes=18,regions=36,batches=2,epochs=2,batch_size=32,latent=4,seed=13,
                               matched_cell_order=n,means=320,variances=320,losses=2,max_absolute_error=errors),
                exit_checks=dict(matched=0,order=2,fractional=2,missing_layer=3))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java",default="java")
    parser.add_argument("--jar",type=lambda p:Path(p).resolve(),required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    with TemporaryDirectory(prefix="multivi-verification-") as temp:
        result=check(args,Path(temp))
    with args.out.open("x",encoding="utf-8") as f:
        json.dump(result,f,sort_keys=True,indent=2)
        f.write("\n")
    print(result)
