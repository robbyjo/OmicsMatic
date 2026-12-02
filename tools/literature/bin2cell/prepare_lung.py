"""Select a registered TMA9 patch from deposited lung counts, morphology and published cells."""
import gzip
import json
from pathlib import Path
import sys
import shutil
import cv2
import h5py
import numpy as np
import pandas as pd
import tifffile
import anndata as ad
from prepare_controls import subset_counts

def main(root):
    r=Path(root).resolve()
    ref=r/"references"
    case=r/"controls/GSM9021740"
    case.mkdir()
    with h5py.File(r/"deposited-lung.h5ad") as h:
        xy=h["obsm/spatial"][:]
        tiles,n=np.unique(np.floor(xy/512).astype(int),axis=0,return_counts=True)
        cx,cy=(tiles[n.argmax()]*512+256).tolist()
        labels=h["obs/labels_joint_source"]
        category=[k.decode() for k in labels["categories"][:]]
        source_counts={k:int(v) for k,v in zip(category,np.bincount(labels["codes"][:]),strict=True)}
        info=dict(published_cells=len(xy),published_genes=len(h["var/_index"]),published_source_counts=source_counts)
    x,y=cx-512,cy-512
    pixels=tifffile.memmap(r/"lung-slide.tif",page=0,mode="r")
    rgb=pixels[y:y+1024,x:x+1024,:3].copy()
    cv2.imwrite(str(case/"image.png"),cv2.cvtColor(rgb,cv2.COLOR_RGB2BGR))
    with gzip.open(next(ref.glob("GSM9021740*tissue_positions*"))) as f,(case/"positions.parquet").open("xb") as o:shutil.copyfileobj(f,o,4<<20)
    try: pos=pd.read_parquet(case/"positions.parquet",engine="fastparquet")
    finally:(case/"positions.parquet").unlink()
    pos=pos[(pos.in_tissue==1)&pos.pxl_row_in_fullres.between(y+156,y+867)&pos.pxl_col_in_fullres.between(x+156,x+867)].set_index("barcode")
    mat,var,ids=subset_counts(r/"lung-counts.h5",pos.index)
    pos=pos.loc[ids].copy()
    offsets=pos[["array_row","array_col"]].min()
    pos["array_row"]-=offsets.iloc[0]
    pos["array_col"]-=offsets.iloc[1]
    s=json.load(gzip.open(next(ref.glob("GSM9021740*scalefactors*"))))
    obs=pos[["in_tissue","array_row","array_col"]].copy()
    a=ad.AnnData(mat,obs=obs,var=var)
    a.obsm["spatial"]=pos[["pxl_col_in_fullres","pxl_row_in_fullres"]].to_numpy().astype(float)
    # The large-slide path only uses hires dimensions and scale for geometry checks.
    # Restore the actual deposited hires picture and its original scale.
    with h5py.File(r/"deposited-lung.h5ad") as h:
        imgs=h["uns/spatial/TMA9/images"]
        a.uns["spatial"]={"TMA9":{"scalefactors":dict(s),"images":{"hires":imgs["hires"][:],"lowres":imgs["lowres"][:]},"metadata":{}}}
    a.write_h5ad(case/"full-frame.h5ad",compression="gzip")
    a.obsm["spatial"]-=np.array([x,y])
    s.update(tissue_hires_scalef=0.5,tissue_lowres_scalef=0.25)
    a.uns["spatial"]["TMA9"].update(scalefactors=s,images={k:cv2.resize(rgb,None,fx=f,fy=f,interpolation=cv2.INTER_AREA) for k,f in [("hires",0.5),("lowres",0.25)]})
    a.write_h5ad(case/"bins.h5ad",compression="gzip")
    info.update(image_origin_xy=[x,y],array_offset_rc=offsets.tolist(),array_shape=(pos[["array_row","array_col"]].max()+1).tolist(),filtered_bins=a.n_obs,raw_genes=a.n_vars,raw_umi=int(mat.sum()),selection="Densest 512-square tile of deposited cell centroids; 1024-square image centered there, with 156-pixel inner margin for bins.")
    (case/"geometry.json").write_text(json.dumps(info,indent=2)+"\n")
    print(info)
if __name__=="__main__":main(sys.argv[1])
