"""R020 GPU graph checks on the public sample embedding and synthetic RSS inputs."""
import argparse
import ast
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from typing import Literal, Optional
import urllib.request

import h5py
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial.distance import cdist
import scanpy as sc

SOURCE = "9c0e5a027d36caee9f91224fe2c96ecd99d5ec9c4666ff62557c4ceb6764b9d8"
EMBEDDING = "eb0ecbb95087b51a9c3611d3a32b485fd20608909e08fb9e05054afc9a88b59d"
URL = ("https://raw.githubusercontent.com/theislab/neural_organoid_atlas/"
       "2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8/supplemental_files/"
       "organoids_scpoli_herarchical123_sample_embedding.h5ad")


def check(val,msg):
    if not val:
        raise ValueError(msg)


def truth(x,y,k,self_search=False,metric="euclidean"):
    dist=cdist(y,x,metric=metric)
    if self_search:
        np.fill_diagonal(dist,-1)
    ix=np.argsort(dist,kind="stable")[:,:k]
    if self_search:
        np.fill_diagonal(dist,0)
    return ix,np.take_along_axis(dist,ix,axis=1)


def weights(source,x,y):
    code=(source/"wknn.py").read_bytes()
    check(hashlib.sha256(code).hexdigest()==SOURCE,"Unexpected HNOCA-tools version")
    tree=ast.parse(code)
    tree.body=[f for f in tree.body if isinstance(f,ast.FunctionDef) and f.name in ("get_wknn","nn2adj")]
    namespace=dict(np=np,pd=pd,sparse=sparse,Optional=Optional,Literal=Literal)
    exec(compile(tree,"wknn.py","exec"),namespace)
    # Hand the original weighting functions exact independent distance/index pairs.
    def build(ref,query=None,k=100):
        ix,d=truth(ref,ref if query is None else query,k,query is None)
        return namespace["nn2adj"]((d,ix),len(ix),len(ref))
    namespace["build_nn"]=build
    return namespace["get_wknn"](x,y,k=100,query2ref=True,ref2query=False).toarray()


def save(p,x,prefix):
    with p.open("w",encoding="utf8") as f:
        f.write("id"+"".join("\tPC"+str(i) for i in range(x.shape[1]))+"\n")
        for i,row in enumerate(x):
            f.write(prefix+str(i)+"\t"+"\t".join(map(str,row.tolist()))+"\n")


def run(a,out,*args,expected=0):
    result=subprocess.run([a.java,"-jar",a.jar,"gpu-atlas",*args,"--out",out,"--no-log","--no-config"],
                          capture_output=True,timeout=480)
    check(result.returncode==expected, str((result.returncode,result.stderr[-540:])))
    check(json.loads((out/"analysis-status.json").read_text())["exit_code"]==expected,"status")
    if expected:
        check(not (out/"reference-neighbors.tsv").exists(),"scored invalid data")
        return
    manifest=(out/"manifest.yaml").read_text(encoding="utf8")
    check("OpenCL" in manifest and "gpu:" in manifest,"No GPU evidence")


def compare(p,kind,ix,d):
    got=np.loadtxt(p/(kind+"-neighbors.tsv"),dtype=int,ndmin=2)
    dist=np.loadtxt(p/(kind+"-distances.tsv"),ndmin=2)
    check(np.array_equal(got,ix),f"{kind} neighbor mismatch")
    np.testing.assert_allclose(d,dist,atol=3e-12,rtol=3e-12)
    return float(np.max(np.abs(dist-d)))


def verify(a,base):
    with urllib.request.urlopen(URL,timeout=90) as f:
        content=f.read(162601)
    check(hashlib.sha256(content).hexdigest()==EMBEDDING,"Published embedding changed")
    with h5py.File(io.BytesIO(content),"r") as f:
        data=np.asarray(f["X"],dtype=np.float64)
    check(data.shape==(396,5),"Public sample dimensions")
    # Every published row participates. These are sample vectors, not cell identities.
    ref,query=data[:277],data[277:]
    root=base/"coords"
    root.mkdir()
    save(root/"reference-sampled.tsv",ref,"r")
    save(root/"query-sampled.tsv",query,"q")
    (root/"labels.txt").write_text("A\nB\nC\nD\n")
    lab=np.arange(len(ref))%4
    (root/"reference-labels.tsv").write_text("".join(f"r{i}\t{'ABCD'[v]}\n" for i,v in enumerate(lab)))
    mapped=base/"map"
    run(a,mapped,"map","--mapping",root)
    rr,dr=truth(ref,ref,100,True)
    qr,dq=truth(ref,query,100)
    err=max(compare(mapped,"reference",rr,dr),compare(mapped,"query",qr,dq))
    w=weights(a.source,ref,query)
    w0=np.take_along_axis(w,qr,axis=1)
    np.testing.assert_allclose(w0,np.loadtxt(mapped/"query-weights.tsv"),atol=2e-15,rtol=0)
    expected=w@np.eye(4)[lab]
    scores=np.zeros_like(expected)
    with (mapped/"scores.tsv").open() as f:
        for row in csv.DictReader(f,delimiter="\t"):
            scores[int(row["cell"][1:]),"ABCD".index(row["label"])]=float(row["score"])
    np.testing.assert_allclose(expected,scores,atol=1e-12,rtol=0)
    with (mapped/"predictions.tsv").open() as f:
        predictions=list(csv.DictReader(f,delimiter="\t"))
    check([p["best_label"] for p in predictions]==["ABCD"[i] for i in expected.argmax(axis=1)],"label transfer")
    # 128 separated groups keep resolution 80 informative. Run Scanpy's public API independently.
    rng=np.random.default_rng(360)
    x=np.repeat(rng.normal(size=(128,20)),38,axis=0)+rng.normal(scale=.08,size=(4864,20))
    rss=base/"rss.tsv"
    save(rss,x,"x")
    clustered=base/"cluster"
    run(a,clustered,"cluster","--input",rss,"--python",sys.executable)
    ad=sc.AnnData(x)
    sc.pp.neighbors(ad,use_rep="X",n_neighbors=30,metric="cosine",transformer="sklearn")
    sc.tl.leiden(ad,resolution=80,random_state=0,n_iterations=-1,directed=True,
                 use_weights=True,flavor="leidenalg")
    graph=sparse.load_npz(clustered/"connectivities.npz")
    target=ad.obsp["connectivities"]
    delta=graph-target
    err_graph=float(abs(delta).max())
    check(err_graph<3e-5,"Scanpy graph error "+str(err_graph))
    obs=pd.read_csv(clustered/"clusters.tsv",sep="\t")
    check(obs.cell.tolist()==[f"x{i}" for i in range(len(x))],"cluster id order")
    z=obs.cluster.to_numpy()
    y=ad.obs.leiden.to_numpy()
    def partition(labels):
        return {tuple(np.flatnonzero(labels==v)) for v in np.unique(labels)}
    check(partition(z)==partition(y) and 1<len(set(z))<len(z),"Scanpy Leiden mismatch")
    for start in range(0,len(x),256):
        ii,dd=truth(x,x[start:start+256],30,False,"cosine")
        if start==0:
            got=np.loadtxt(clustered/"reference-neighbors.tsv",dtype=int)
            gd=np.loadtxt(clustered/"reference-distances.tsv")
        check(np.array_equal(got[start:start+len(ii)],ii),"cosine neighbors")
        np.testing.assert_allclose(gd[start:start+len(ii)],dd,atol=1e-12,rtol=0)
    # Cross the 8192-reference and 2048-query tile boundaries.
    from scipy.spatial import cKDTree
    r=rng.normal(size=(8273,7))
    v=rng.normal(size=(2051,7))
    save(base/"r",r,"i")
    save(base/"q",v,"j")
    big=base/"large"
    run(a,big,"map","--reference",base/"r","--query",base/"q")
    tree=cKDTree(r)
    for kind,points in [("reference",r),("query",v)]:
        dd,ii=tree.query(points,k=100)
        compare(big,kind,ii,dd)
    run(a,base/"nodevice","map","--mapping",root,"--device","65535",expected=3)
    run(a,base/"missing","cluster","--input",rss,"--python",base/"missing.exe",expected=3)
    save(base/"q",v[:,:6],"j")
    run(a,base/"mismatch","map","--reference",base/"r","--query",base/"q",expected=2)
    return dict(public_embedding_sha256=EMBEDDING,source_sha256=SOURCE,
                public_sample_vectors=len(data),study_cells=0,original_rapids=False,
                nearest_ids=rr.size+qr.size,maximum_distance_error=err,
                weights=w0.size,scores=scores.size,predictions=len(predictions),
                synthetic_tiled_ids=(len(r)+len(v))*100,synthetic_rss_cells=len(x),
                rss_neighbors=got.size,connectivity_entries=graph.nnz,
                maximum_connectivity_error=err_graph,identical_scanpy_partition=True,clusters=len(set(z)),
                missing_device=3,missing_runtime=3,mismatched_features=2)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("java","jar","out","source"):
        parser.add_argument("--"+name,required=True,type=lambda v:Path(v).absolute())
    args=parser.parse_args()
    with TemporaryDirectory() as t:
        report=verify(args,Path(t))
    with args.jar.open("rb") as f:
        report["jar_sha256"]=hashlib.file_digest(f,"sha256").hexdigest()
    with args.out.open("x",encoding="utf8") as f:
        json.dump(report,f,indent=2)
        f.write("\n")
    print(report)
