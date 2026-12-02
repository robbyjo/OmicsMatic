"""Check whole-slide filtering and scaled H&E, then compare the local lung run with deposited cell centroids."""
import argparse
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import shutil
import cv2
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.spatial import cKDTree

def full(r,out,driver):
    import bin2cell as b2c
    src=importlib.util.spec_from_file_location("candidate_bin2cell",driver)
    module=importlib.util.module_from_spec(src)
    src.loader.exec_module(module)
    x=sc.read_10x_h5(r/"lung-counts.h5")
    x.var_names_make_unique()
    sc.pp.filter_genes(x,min_cells=3)
    sc.pp.filter_cells(x,min_counts=1)
    ref=r/"references"
    with gzip.open(next(ref.glob("GSM9021740*tissue_positions*"))) as f,(out/"positions.parquet").open("xb") as dest:shutil.copyfileobj(f,dest,4<<20)
    try:
        pos=pd.read_parquet(out/"positions.parquet",engine="fastparquet").set_index("barcode").loc[x.obs_names]
    finally:(out/"positions.parquet").unlink()
    x.obsm["spatial"]=pos[["pxl_col_in_fullres","pxl_row_in_fullres"]].to_numpy()
    with h5py.File(r/"deposited-lung.h5ad") as h:
        pub=h["uns/spatial/TMA9"]
        x.uns["spatial"]={"TMA9":{"images":{"hires":pub["images/hires"][:]},"scalefactors":json.load(gzip.open(next(ref.glob("GSM9021740*scalefactors*"))))}}
        pub_ids=h["var/gene_ids"].asstr()[:]
        ids=x.var.gene_ids.to_numpy()
        same_genes=bool(np.array_equal(ids,pub_ids))
        nmatch=int(np.sum(x.var.n_cells.to_numpy()==h["var/n_cells"][:])) if same_genes else 0
        assert same_genes and nmatch==len(ids)
        module.scaled_he(b2c,x,r/"lung-slide.tif",0.38,out/"full.png","spatial_cropped_150_buffer")
        predicted=x.uns["spatial"]["TMA9"]["images"]["0.38_mpp_150_buffer"]
        expected=pub["images/0.38_mpp_150_buffer"]
        assert predicted.shape==expected.shape
        mismatched=0
        for i in range(0,len(predicted),128):
            mismatched+=int(np.count_nonzero(np.any(predicted[i:i+128]!=expected[i:i+128],axis=2)))
        result=dict(whole_retained_bins=x.n_obs,whole_published_gene_ids=len(ids),whole_equal_gene_detection_counts=nmatch,
                    whole_image_shape_yx=list(expected.shape[:2]),whole_compared_rgb_pixels=int(np.prod(expected.shape[:2])),
                    whole_different_rgb_pixels=mismatched)
    return result

def region(r):
    g=json.loads((r/"controls/GSM9021740/geometry.json").read_text())
    fit=sc.read_h5ad(r/"runs/lung/results/cells.h5ad")
    z=fit.obsm["spatial"]
    with h5py.File(r/"deposited-lung.h5ad") as h:
        p=h["obsm/spatial"][:]
        minxy=np.asarray(g["image_origin_xy"])+256
        maxxy=np.asarray(g["image_origin_xy"])+768
        inside=lambda xy:np.all((xy>=minxy)&(xy<maxxy),axis=1)
        local=np.where(inside(z))[0]
        released=np.where(inside(p))[0]
        dt,near=cKDTree(p).query(z[local])
        reverse=cKDTree(z).query(p[near])[1]
        mutual=reverse==local
        match=mutual&(dt*0.2206559049597878<=2)
        assert len(local)>0 and len(released)>0 and np.any(match)
        result=dict(released_cells_in_inner_window=len(released),local_cells_in_inner_window=len(local),
                    mutual_centroids_within_2um=int(match.sum()),exact_centroids_within_1e_6_pixels=int(np.sum(dt<=1e-6)),
                    median_nearest_centroid_distance_um=float(np.median(dt)*0.2206559049597878),inner_window_xy=[minxy.tolist(),maxxy.tolist()])
    return result

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path);p.add_argument("driver",type=Path);p.add_argument("--region",action="store_true")
    a=p.parse_args()
    r=a.root.resolve()
    if a.region:
        result=region(r)
        name="deposit-centroids.json"
    else:
        output=r/"direct-whole"
        output.mkdir()
        result=full(r,output,a.driver)
        name="deposit-whole.json"
    (r/name).write_text(json.dumps(result,indent=2)+"\n")
    print(result)
