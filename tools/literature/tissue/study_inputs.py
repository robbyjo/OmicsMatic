"""Recover the public P009 mouse proximity subset and the Buckley SVZ RNA reference by immutable version."""
import argparse
import ast
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
from pathlib import Path
import time

import h5py
import numpy as np
import pandas as pd
import requests
from sklearn.neighbors import BallTree


def get(stage, record, name, memory):
    record = json.loads((stage / "refs" / f"zenodo-{record}.json").read_bytes())
    desc = next(f for f in record["files"] if f["key"] == name)
    size, url = desc["size"], desc["links"]["self"]
    path = stage / "refs" / name
    out = io.BytesIO() if memory else path.open("xb")
    sha, md5 = hashlib.sha256(), hashlib.md5()
    block = 64 << 20
    def piece(start):
        end = min(size, start + block) - 1
        for attempt in range(5):
            res = requests.get(url, headers={"Range": f"bytes={start}-{end}"}, timeout=(30, 240))
            if res.status_code == 429:
                time.sleep(max(60, int(res.headers.get("Retry-After", 60))))
                continue
            res.raise_for_status()
            assert res.status_code == 206 and res.headers["Content-Range"] == f"bytes {start}-{end}/{size}"
            assert len(res.content) == end - start + 1
            return res.content
        raise RuntimeError("Zenodo rate limit persisted")
    with ThreadPoolExecutor(6) as pool:
        for buf in pool.map(piece, range(0, size, block)):
            out.write(buf); sha.update(buf); md5.update(buf)
    assert out.tell() == size and desc["checksum"] == "md5:" + md5.hexdigest()
    info = dict(source=url, bytes=size, sha256=sha.hexdigest(), md5=md5.hexdigest(), license=record["metadata"]["license"]["id"])
    (stage / "analysis" / (name + ".source.json")).write_text(json.dumps(info, indent=2) + "\n")
    if memory:
        out.seek(0)
        return out
    out.close()
    return path


def column(group, key):
    x = group[key]
    if isinstance(x, h5py.Group):
        codes = x["codes"][:]
        assert (codes >= 0).all()
        return x["categories"].asstr()[:][codes]
    return x.asstr()[:] if x.dtype.kind in "OSU" else x[:]


def extract(stage, coarse=False):
    raw = get(stage, "13883177", "aging_coronal.h5ad", True)
    nb = json.loads((stage/"refs/source/6A_cellular_proximity_imputation_setup.ipynb").read_bytes())
    types = ast.literal_eval(ast.parse("".join(nb["cells"][2]["source"])).body[0].value)
    limits = ast.literal_eval(ast.parse("".join(nb["cells"][3]["source"])).body[0].value)
    with h5py.File(raw, "r") as f:
        obs = f["obs"]
        meta = pd.DataFrame({k:column(obs,k) for k in ("mouse_id","celltype","region","age","volume")})
        if not coarse:
            meta["region"] = column(obs,"subregion")  # quick_setup.py maps adata.obs.region = adata.obs.subregion
        coords = f["obsm/spatial"][:]
        genes = column(f["var"], "_index")
        meta["x"],meta["y"] = coords.T
        selected = np.zeros(len(meta), dtype=bool)
        effectors = ["T cell","NSC","Neuroblast"]
        for effector in effectors:
            label = np.full(len(meta), "Other", dtype="U5")
            for mouse, group in meta.groupby("mouse_id",sort=True):
                ix = group.index.to_numpy()
                source = ix[group.celltype.to_numpy()==effector]
                if len(source) < 2:
                    continue
                ds = BallTree(coords[source],leaf_size=2).query(coords[ix],k=2)[0]
                distances = ds[:,0].copy()
                distances[ds[:,0]==0] = ds[ds[:,0]==0,1]
                for (ct, area), g in group.groupby(["celltype","region"]):
                    if ct not in types or area not in limits:
                        continue
                    ids = g.index.to_numpy()
                    d = distances[np.searchsorted(ix,ids)]
                    near, eligible = np.flatnonzero(d < limits[area]), np.flatnonzero(d >= limits[area])
                    if len(eligible)>=len(near)>0:
                        far = eligible[np.argpartition(d[eligible], -len(near))[-len(near):]]
                        label[ids[near]] = "Near"
                        label[ids[far]] = "Far"
                selected[source] = True
            selected |= label != "Other"
            meta["proximity_"+effector.replace(" ","_")] = label
        selected |= np.isin(meta.celltype,effectors)
        indices = np.flatnonzero(selected)
        values = []
        for lo in range(0,len(meta),16384):
            used = indices[(indices>=lo)&(indices<lo+16384)]
            if len(used):
                values.append(f["X"][lo:lo+16384][used-lo])
        out=stage/("refs/P009-coronal-coarse-sensitivity.h5" if coarse else "refs/P009-coronal-proximity.h5")
        with h5py.File(out,"x") as dest:
            dest.create_dataset("counts",data=np.concatenate(values),compression="gzip")
            dest.create_dataset("source_row",data=indices,compression="gzip")
            dest.create_dataset("genes",data=np.asarray(genes,dtype=h5py.string_dtype()))
            for k in meta:
                v=meta[k].to_numpy()[indices]
                if v.dtype.kind in "OSU":v=np.asarray(v,dtype=h5py.string_dtype())
                dest.create_dataset(k,data=v,compression="gzip")
        keep=meta.iloc[indices]
        report=dict(total_rows=len(meta),selected=len(keep),published_rows=26222,genes=len(genes),
                    mice=int(keep.mouse_id.nunique()),cell_types=keep.celltype.value_counts().to_dict(),
                    region_counts=keep.region.value_counts().to_dict(),proximity={e:keep["proximity_"+e.replace(" ","_")].value_counts().to_dict() for e in effectors},
                    qualification="Applied published group-wise selection to the original coronal deposit in source order. The notebook's input was a separate, unreleased clock file. Row counts alone cannot prove identical members.")
        (stage/("analysis/coarse-selection.json" if coarse else "STUDY-COHORT.json")).write_text(json.dumps(report,indent=2)+"\n")
        print("Matched deposit",len(keep),"published",26222,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("stage",type=Path)
    parser.add_argument("source",choices=["Buckley","coronal"])
    parser.add_argument("--coarse-region-sensitivity",action="store_true")
    args=parser.parse_args()
    if args.source=="Buckley":get(args.stage,"7145399","multi_intergrated_seurat_Dec2020.rds",False)
    else:extract(args.stage,args.coarse_region_sensitivity)
