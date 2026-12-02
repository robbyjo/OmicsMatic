"""Build registered Visium HD controls from deposited raw 2-µm count matrices and H&E sections."""
import argparse
import gzip
import json
from pathlib import Path
import shutil
import anndata as ad
import cv2
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

def subset_counts(file,barcodes):
    with h5py.File(file) as h:
        g=h["matrix"]
        names=g["barcodes"][:]
        idx=pd.Index(names).get_indexer([x.encode() for x in barcodes])
        present=idx>=0
        idx=idx[present]
        order=np.argsort(idx)
        idx=idx[order]
        ptr=g["indptr"][:]
        count=np.diff(ptr)[idx]
        data=np.empty(int(count.sum()),dtype=g["data"].dtype)
        indices=np.empty(len(data),dtype=g["indices"].dtype)
        position=0
        for group in np.split(idx,np.flatnonzero(np.diff(idx)>1)+1):
            lo,hi=ptr[group[0]],ptr[group[-1]+1]
            n=hi-lo
            data[position:position+n]=g["data"][lo:hi]
            indices[position:position+n]=g["indices"][lo:hi]
            position+=n
        genes=g["features"]
        var=pd.DataFrame(dict(gene_ids=genes["id"].asstr()[:],feature_types=genes["feature_type"].asstr()[:]),index=genes["name"].asstr()[:])
        mat=sparse.csr_matrix((data,indices,np.r_[0,np.cumsum(count,dtype=np.int64)]),shape=(len(idx),len(var)))
        return mat,var,np.asarray(barcodes)[present][order]

def classic(folder,adata,positions,image,scales):
    # Same filtered counts as the control H5AD, restored to standard 10x HD names.
    vis=folder/"square_002um"
    sp=vis/"spatial"
    sp.mkdir(parents=True)
    with h5py.File(vis/"filtered_feature_bc_matrix.h5","w") as h:
        h.attrs["library_ids"]=np.array([b"control"])
        m=h.create_group("matrix")
        for key,val in [("data",adata.X.data),("indices",adata.X.indices),("indptr",adata.X.indptr),
                        ("barcodes",np.asarray(adata.obs_names,dtype="S")),("shape",adata.shape[::-1])]:
            m.create_dataset(key,data=val)
        f=m.create_group("features")
        for key,val in [("id",adata.var.gene_ids),("name",adata.var_names),("feature_type",adata.var.feature_types),("genome",["mm10"]*adata.n_vars)]:
            f.create_dataset(key,data=np.array([str(x).encode() for x in val]))
    positions.to_csv(sp/"tissue_positions.csv",index_label="barcode")
    (sp/"scalefactors_json.json").write_text(json.dumps(scales))
    for name,mult in [("hires",0.5),("lowres",0.25)]:
        cv2.imwrite(str(sp/("tissue_"+name+"_image.png")),cv2.resize(image,None,fx=mult,fy=mult,interpolation=cv2.INTER_AREA))

def build(ref,out,identifier,origin):
    folder=out/identifier
    folder.mkdir()
    def data(part):return next(ref.glob(identifier+"*"+part))
    scale=json.load(gzip.open(data("scalefactors_json.json.gz")))
    mpp=scale["microns_per_pixel"]
    # Center the count patches in the previously qualified 0.5-µm histology regions.
    cy,cx=[int((v+512)*0.5/mpp) for v in origin]
    y,x=cy-512,cx-512
    temp=folder/"source.btf"
    with gzip.open(data("image.btf.gz")) as i,temp.open("xb") as o:shutil.copyfileobj(i,o,4<<20)
    try:
        full=cv2.imread(str(temp),cv2.IMREAD_COLOR)
        if full is None:raise OSError("Could not decode source slide")
        img=full[y:y+1024,x:x+1024].copy()
        del full
        if img.shape!=(1024,1024,3):raise ValueError("Patch outside slide")
        cv2.imwrite(str(folder/"image.png"),img)
    finally:
        temp.unlink()
    temp=folder/"positions.parquet"
    with gzip.open(data("tissue_positions.parquet.gz")) as i,temp.open("xb") as o:shutil.copyfileobj(i,o,4<<20)
    try:
        pos=pd.read_parquet(temp,engine="fastparquet")
        pos=pos[(pos.in_tissue==1)&pos.pxl_row_in_fullres.between(y+156,y+867)&pos.pxl_col_in_fullres.between(x+156,x+867)].copy()
    finally:
        temp.unlink()
    pos=pos.set_index("barcode")
    mat,var,ids=subset_counts(data("matrix.h5"),pos.index)
    pos=pos.loc[ids].copy()
    absolute=pos[["pxl_col_in_fullres","pxl_row_in_fullres"]].copy()
    offset=pos[["array_row","array_col"]].min()
    pos["array_row"]-=offset["array_row"]
    pos["array_col"]-=offset["array_col"]
    pos["pxl_row_in_fullres"]-=y
    pos["pxl_col_in_fullres"]-=x
    scale.update(tissue_hires_scalef=0.5,tissue_lowres_scalef=0.25)
    adata=ad.AnnData(mat,obs=pos[["in_tissue","array_row","array_col"]].copy(),var=var)
    adata.obsm["spatial"]=pos[["pxl_col_in_fullres","pxl_row_in_fullres"]].to_numpy()
    adata.uns["spatial"]={"control":{"images":{k:cv2.cvtColor(cv2.resize(img,None,fx=f,fy=f,interpolation=cv2.INTER_AREA),cv2.COLOR_BGR2RGB) for k,f in [("hires",0.5),("lowres",0.25)]},"scalefactors":scale,"metadata":{}}}
    adata.write_h5ad(folder/"bins.h5ad",compression="gzip")
    classic(folder,adata,pos,img,scale)
    sex="Mal" if identifier.endswith("74") else "Fem"
    samples=np.where(pos.array_col<=pos.array_col.median(),sex+"-control-A",sex+"-control-B")
    pd.DataFrame(dict(barcode=pos.index,sample=samples,x=absolute.iloc[:,0],y=absolute.iloc[:,1])).to_csv(folder/"sample-map.tsv",sep="\t",index=False)
    return dict(accession=identifier,absolute_image_origin_yx=[y,x],array_offset_rc=offset.tolist(),array_shape=(pos[["array_row","array_col"]].max()+1).tolist(),
                raw_features=adata.n_vars,selected_bins=adata.n_obs,raw_nonzero=adata.X.nnz,raw_umis=int(adata.X.sum()),input_mpp=mpp)

def main():
    p=argparse.ArgumentParser();p.add_argument("references",type=Path);p.add_argument("output",type=Path);a=p.parse_args()
    a.output.mkdir()
    cv2.setNumThreads(1)
    cases=[build(a.references,a.output,i,o) for i,o in [("GSM8874474",(3584,6656)),("GSM8874475",(9728,5120))]]
    (a.output/"geometry.json").write_text(json.dumps(cases,indent=2)+"\n")
    print(cases)
if __name__=="__main__":
    main()
