"""Run direct original bin2cell calls and compare them with a completed packaged result."""
import argparse
import json
import os
from pathlib import Path
import shutil
import sys
import zipfile

def main():
    p=argparse.ArgumentParser()
    for key in ("root","case","accession"):p.add_argument(key)
    a=p.parse_args()
    r=Path(a.root).resolve()
    os.environ.update(KERAS_HOME=str(r/("reference-keras-"+a.case)),MPLCONFIGDIR=str(r/"mpl"),
        NUMBA_CACHE_DIR=str(r/"numba"),TF_NUM_INTRAOP_THREADS="1",TF_NUM_INTEROP_THREADS="1",CUDA_VISIBLE_DEVICES="-1")
    lung=a.case=="lung"
    if not lung:sys.path.insert(0,str(Path(sys.prefix)/"omicsmatic-wrappers/0.3.0"))
    import bin2cell as b2c
    import cv2
    import scanpy as sc
    import numpy as np
    import pandas as pd
    from scipy.sparse import load_npz
    from scipy.io import mmwrite
    from importlib.metadata import version
    assert version("bin2cell")==("0.3.2" if lung else "0.3.0")
    base=r/"controls"/a.accession
    ref=r/("direct-"+a.case)
    ref.mkdir()
    observed=r/"runs"/a.case/"results"
    raw=sc.read_h5ad(base/"bins.h5ad")
    raw.var_names_make_unique()
    x=raw.copy()
    key="spatial_cropped_150_buffer" if lung else "spatial_cropped"
    mpp=0.38 if lung else 0.5
    next(iter(x.uns["spatial"].values()))["metadata"]["source_image_path"]=str(base/"image.png")
    for model in (["2D_versatile_he","2D_versatile_fluo"] if lung else ["2D_versatile_he"]):
        folder=Path(os.environ["KERAS_HOME"])/"models/StarDist2D"/model
        folder.mkdir(parents=True)
        source=r/"references"/("python_"+model+".zip")
        shutil.copyfile(source,folder/(model+".zip"))
        with zipfile.ZipFile(source) as z:
            for f in ("config.json","thresholds.json","weights_best.h5"):(folder/f).write_bytes(z.read(f))
    sc.pp.filter_genes(x,min_cells=3)
    sc.pp.filter_cells(x,min_counts=1)
    b2c.scaled_he_image(x,mpp=mpp,save_path=str(ref/"he.png"))
    b2c.destripe(x)
    kw=dict(block_size=384,min_overlap=64,context=64,prob_thresh=0.1 if lung else 0.01)
    if lung:kw["nms_thresh"]=0.1
    b2c.stardist(str(ref/"he.png"),str(ref/"he.npz"),stardist_model="2D_versatile_he",**kw)
    b2c.insert_labels(x,str(ref/"he.npz"),basis="spatial",spatial_key=key,mpp=mpp,labels_key="labels_he")
    b2c.expand_labels(x,labels_key="labels_he",expanded_labels_key="labels_he_expanded",**({"algorithm":"volume_ratio"} if lung else {}))
    if lung:
        dims=np.asarray(raw.obs[["array_row","array_col"]].max(),dtype=int)
        b2c.check_array_coordinates(x,row_max=int(dims[0]),col_max=int(dims[1]))
        b2c.grid_image(x,"n_counts_adjusted",mpp=0.38,sigma=5,save_path=str(ref/"expression.png"))
        b2c.stardist(str(ref/"expression.png"),str(ref/"expression.npz"),stardist_model="2D_versatile_fluo",**kw)
        b2c.insert_labels(x,str(ref/"expression.npz"),basis="array",mpp=0.38,labels_key="labels_gex")
        b2c.salvage_secondary_labels(x)
        cells=b2c.bin_to_cell(x,labels_key="labels_joint",spatial_keys=["spatial",key])
    result={}
    def compare_matrix(a,b):
        assert a.shape==b.shape
        delta=(a-b).tocsr()
        err=float(np.max(np.abs(delta.data),initial=0))
        assert err<1e-8,err
        return dict(shape=list(a.shape),nonzero=int(a.nnz),max_absolute_difference=err)
    def numeric(a,b):
        aa=np.asarray(a);bb=np.asarray(b)
        np.testing.assert_allclose(aa,bb,rtol=0,atol=1e-7)
        return float(np.max(np.abs(aa-bb),initial=0))
    actual=sc.read_h5ad(observed/"bins.h5ad")
    assert x.obs_names.equals(actual.obs_names) and x.var_names.equals(actual.var_names)
    result["destriped_bins"]=compare_matrix(x.X,actual.X)
    result["destripe_adjusted_totals_max_difference"]=numeric(x.obs["n_counts_adjusted"],actual.obs["n_counts_adjusted"])
    result["crop_coordinate_difference"]=numeric(x.obsm[key],actual.obsm[key])
    fields=["labels_he","labels_he_expanded"]+(["labels_gex","labels_joint","labels_joint_source"] if lung else [])
    for k in fields:np.testing.assert_array_equal(x.obs[k].to_numpy(),actual.obs[k].to_numpy())
    result["assignment_fields"]=fields
    result["bins_compared"]=x.n_obs
    result["label_mismatches"]=0
    for k in (["he","expression"] if lung else ["he"]):
        np.testing.assert_array_equal(cv2.imread(str(ref/(k+".png"))),cv2.imread(str(observed/"images"/(k+".png"))))
        got=load_npz(observed/"labels"/(k+".npz"));want=load_npz(ref/(k+".npz"))
        assert got.shape==want.shape and (got!=want).nnz==0
        result[k+"_image_pixels"]=int(np.prod(got.shape))
    if lung:
        c=sc.read_h5ad(observed/"cells.h5ad")
        assert cells.obs_names.equals(c.obs_names) and cells.var_names.equals(c.var_names)
        for k in ("object_id","labels_joint_source","bin_count"):np.testing.assert_array_equal(cells.obs[k].to_numpy(),c.obs[k].to_numpy())
        for k in ("array_row","array_col"):numeric(cells.obs[k],c.obs[k])
        origin=json.loads((base/"geometry.json").read_text())["image_origin_xy"]
        numeric(cells.obsm["spatial"]+origin,c.obsm["spatial"])
        numeric(cells.obsm[key],c.obsm[key])
        result["cell_expression"]=compare_matrix(cells.X,c.X)
        result["rescued_cells"]=int((cells.obs.labels_joint_source=="secondary").sum())
        result["primary_cells"]=int((cells.obs.labels_joint_source=="primary").sum())
        assert result["rescued_cells"]>0 and result["primary_cells"]>0
    else:
        mmwrite(ref/"raw.mtx",raw.X.T)
        pd.Series(raw.obs_names).to_csv(ref/"barcodes.tsv",sep="\t",header=False,index=False)
        pd.Series(raw.var["gene_ids"].values).to_csv(ref/"features.tsv",sep="\t",header=False,index=False)
        x.obs[["labels_he","labels_he_expanded"]].to_csv(ref/"labels.tsv",sep="\t",index_label="barcode")
    (ref/"comparison.json").write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":main()
