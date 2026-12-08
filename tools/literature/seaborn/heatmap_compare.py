"""Compare labelled matrices, linkage topology, branch lengths, and displayed colors to original seaborn.

Inputs: public P174 S8 tabular data and two P014 variance-selected, standardized matrices.
Run source and compare under the same qualified seaborn environment. See HEATMAP.md.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
import scipy
import seaborn as sns


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cases():
    yield "ordinary", "group-means", "heatmap", {}
    yield "cluster", "group-means", "clustermap", {}
    yield "column-z", "group-means", "clustermap", dict(z_score=1, cmap="mako")
    yield "column-range", "group-means", "clustermap", dict(standard_scale=1, cmap="viridis_r")
    yield "row-z", "statistics", "clustermap", dict(z_score=0, cmap="vlag")
    yield "row-range", "statistics", "clustermap", dict(standard_scale=0, cmap="icefire")
    yield "cityblock", "statistics", "clustermap", dict(metric="cityblock", method="complete", cmap="RdBu")
    yield "correlation", "statistics", "clustermap", dict(metric="correlation", col_cluster=False, cmap="Blues")
    yield "cosine", "statistics", "clustermap", dict(metric="cosine", col_cluster=False)
    yield "ward", "statistics", "clustermap", dict(method="ward")
    yield "fixed-axes", "group-means", "clustermap", dict(row_cluster=False, col_cluster=False, vmin=10, vmax=80)
    yield "masked", "masked", "heatmap", {}
    for method in ("average", "single", "complete", "ward", "weighted"):
        yield "tied-"+method, "ties", "clustermap", dict(method=method)
    for table in ("proteomics", "proteomics100","source25"):
        for op in ("clustermap", "heatmap"):
            yield table+"-"+op, table, op, {}


def prepare(w):
    path = w/"inputs/s8.tsv"
    assert digest(path)=="df205af3bb47f8f1a93c32858c5b22ef55f4807dbf35150979eff58098fa246a"
    s8 = pd.read_csv(path, sep="\t", float_precision="round_trip")
    idx = s8.chromosome+":"+s8.start.astype(str)+"-"+s8.stop.astype(str)
    frame = s8[["mean_percent_cases", "mean_percent_controls"]].set_axis(idx)
    frame.index.name = "region"
    assert frame.shape==(598,2) and frame.index.is_unique
    frame.to_csv(w/"inputs/group-means.tsv",sep="\t")
    fields = ["difference_percentage_points","CpGs","mean_percent_cases","mean_percent_controls"]
    quantitative = s8.loc[:95,fields].set_axis(idx[:96])
    quantitative.index.name = "region"
    quantitative.to_csv(w/"inputs/statistics.tsv",sep="\t")
    ties = frame.iloc[:6].copy()
    ties.iloc[:,:] = [[1,1],[1,0],[0,1],[0,0],[1,1],[2,0]]
    ties.to_csv(w/"inputs/ties.tsv",sep="\t")
    masked=frame.iloc[:3].copy()
    masked.iloc[0,1]=np.nan
    masked.to_csv(w/"inputs/masked.tsv",sep="\t",na_rep="NA")


def source(w, only=None):
    if not only: prepare(w)
    out=w/"original"
    out.mkdir(exist_ok=bool(only))
    for label,table,op,kw in cases():
        if only and not label.startswith(only): continue
        dest=out/label
        dest.mkdir()
        data=pd.read_csv(w/"inputs"/(table+".tsv"),sep="\t",index_col=0,float_precision="round_trip")
        if op=="clustermap":
            g=sns.clustermap(data,**kw)
            shown, fig, mesh=g.data2d, g.fig, g.ax_heatmap.collections[0]
            trees=[g.dendrogram_row,g.dendrogram_col]
        else:
            fig,ax=plt.subplots()
            mesh=sns.heatmap(data,ax=ax,**kw).collections[0]
            shown,trees=data,[None,None]
        shown.to_csv(dest/"matrix.tsv",sep="\t",na_rep="NaN")
        for axis,tree,n in zip(("row","col"),trees,data.shape):
            order=tree.reordered_ind if tree is not None else range(n)
            (dest/(axis+"-order.json")).write_text(json.dumps(list(map(int,order))))
            z=tree.linkage if tree is not None else np.zeros((0,4))
            np.savetxt(dest/(axis+"-linkage.tsv"),z,delimiter="\t",header="left\tright\theight\tcount",comments="")
        fig.canvas.draw()
        rgba=np.rint(mesh.get_facecolors().reshape(*shown.shape,4)*255).astype(int)
        rgb=rgba[:,:,:3].copy()
        rgb[rgba[:,:,3]==0]=[255,255,255]
        np.save(dest/"colors.npy",rgb)
        fig.savefig(dest/"heatmap.png")
        plt.close(fig)
        print(label,flush=True)

def inner_pixels(start,stop,n):
    edges=np.floor(start+np.arange(n+1)*(stop-start)/n+.5).astype(int)
    return [(i,a+(b-a-1)//3) for i,(a,b) in enumerate(zip(edges[:-1],edges[1:])) if b>a]


def compare(w,jar,dirname):
    out=w/dirname
    out.mkdir()
    profiles={}
    errors=[]
    for label,table,op,kw in cases():
        dest,ref=out/label,w/"original"/label
        path=w/"inputs"/(table+".tsv")
        cmd=["java","-Djava.awt.headless=true","-jar",str(jar),"seaborn",op,"--input",str(path),"--out",str(dest)]
        for k,v in kw.items():
            cmd+=["--"+k.replace("_","-"),str(v).lower() if isinstance(v,bool) else str(v)]
        executed=subprocess.run(cmd,capture_output=True,text=True)
        assert executed.returncode==0,(label,executed.stdout,executed.stderr)
        try:
            r,j=[pd.read_csv(d/"matrix.tsv",sep="\t",index_col=0,float_precision="round_trip") for d in [ref,dest]]
            assert r.index.equals(j.index) and r.columns.equals(j.columns),"matrix axes"
            assert np.allclose(r,j,rtol=1e-12,atol=1e-12,equal_nan=True),"scaled values"
            profile=dict(input_sha256=digest(path),cells=int(r.size),nan_cells=int(r.isna().sum().sum()),
                         max_matrix_abs=float(np.nanmax(abs(r.values-j.values))))
            for axis in ["row","col"]:
                original=json.loads((ref/(axis+"-order.json")).read_text())
                exported=pd.read_csv(dest/(axis+"-order.tsv"),sep="\t")
                assert exported.input_index.tolist()==original,axis+" order"
                rlink,jlink=[pd.read_csv(d/(axis+"-linkage.tsv"),sep="\t",float_precision="round_trip") for d in [ref,dest]]
                keys=["left","right","count"]
                assert np.array_equal(rlink[keys],jlink[keys]),axis+" linkage children/count"
                assert np.allclose(rlink.height.to_numpy(dtype=float),jlink.height.to_numpy(dtype=float),rtol=1e-11,atol=1e-12),axis+" linkage height"
                profile[axis]=dict(leaves=len(original),merges=len(rlink),max_height_abs=float(abs(rlink.height-jlink.height).max()) if len(rlink) else 0.)
            rgb=np.load(ref/"colors.npy")
            im=np.asarray(Image.open(dest/"heatmap.png").convert("RGB"))
            height,width,_=im.shape
            left=max(60,width//6) if profile["row"]["merges"] else 28
            top=max(50,height//7) if profile["col"]["merges"] else 14
            ys=inner_pixels(top,height-min(150,height//5),len(j))
            xs=inner_pixels(left,width-min(180,width//4),j.shape[1])
            deltas=[int(abs(im[y,x].astype(int)-rgb[i,k]).max()) for i,y in ys for k,x in xs]
            assert max(deltas)<=1,("cell RGB",max(deltas))
            profile.update(visible_cells_compared=len(deltas),max_rgb_channel_delta=max(deltas))
            profiles[label]=profile
        except AssertionError as e:
            errors.append([label,str(e)])
        print(label,errors[-1:] if errors and errors[-1][0]==label else "pass",flush=True)
    receipt=dict(status="PASS" if not errors else "FAIL",jar_sha256=digest(jar),
                 versions=dict(seaborn=sns.__version__,scipy=scipy.__version__,pandas=pd.__version__,
                               numpy=np.__version__,matplotlib=matplotlib.__version__),profiles=profiles,errors=errors)
    (out/"comparison.json").write_text(json.dumps(receipt,indent=2)+"\n")
    if errors: raise ValueError(errors)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=["source","compare"])
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--jar",type=Path)
    p.add_argument("--output",default="native")
    p.add_argument("--only",help="Append new matching source reference cases to an existing original directory")
    a=p.parse_args()
    if a.action=="source": source(a.work,a.only)
    else: compare(a.work,a.jar,a.output)
