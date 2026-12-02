# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the two published bin2cell release workflows in a private working directory."""
import argparse
import csv
import gzip
import importlib.util
import json
import shutil
import struct
import sys
import traceback
from pathlib import Path

OUT=Path("candidate")

def sibling():
    spec=importlib.util.spec_from_file_location("omicsmatic_stardist",Path(__file__).with_name("stardist_driver.py"))
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module

def png_shape(path):
    with path.open("rb") as f:
        data=f.read(24)
    if data[:8]!=b"\x89PNG\r\n\x1a\n" or data[12:16]!=b"IHDR":
        raise ValueError("Could not read generated PNG geometry")
    w,h=struct.unpack(">II",data[16:24])
    return h,w

def scaled_he(b2c,section,image,mpp,dest,cropped_key):
    """Apply the upstream crop and resize to a memory-mapped oversized RGB slide."""
    import cv2
    import numpy as np
    import tifffile
    if image.suffix.lower() in (".tif",".tiff",".btf"):
        with tifffile.TiffFile(image) as tf:
            page=tf.pages[0]
            oversized=page.imagewidth*page.imagelength>(1<<30)
            orientation=page.tags.get("Orientation")
            mapped=page.is_memmappable and int(page.photometric)==2 and int(page.planarconfig)==1 and (orientation is None or int(orientation.value)==1)
        if oversized:
            if not mapped:
                raise ValueError("Oversized TIFF requires a top-left, contiguous uncompressed RGB TIFF. Convert losslessly, preserving full-resolution coordinates.")
            pixels=tifffile.memmap(image,page=0,mode="r")
            if pixels.dtype!=np.uint8 or pixels.ndim!=3 or pixels.shape[2] not in (3,4):
                raise ValueError("Oversized slide must be an 8-bit RGB or opaque RGBA image")
            b2c.actual_vs_inferred_image_shape(section,pixels)
            left,top,right,bottom=b2c.get_crop(section,basis="spatial",spatial_key="spatial",mpp=None,buffer=150)
            patch=pixels[top:bottom,left:right]
            if pixels.shape[2]==4 and any(np.any(patch[i:i+128,:,3]!=255) for i in range(0,len(patch),128)):
                raise ValueError("Oversized RGBA crop contains nonopaque pixels. Supply a losslessly prepared RGB morphology image registered to the original bins.")
            section.obsm[cropped_key]=section.obsm["spatial"].copy()
            section.obsm[cropped_key][:,0]-=left
            section.obsm[cropped_key][:,1]-=top
            library=next(iter(section.uns["spatial"].values()))
            scalef=library["scalefactors"]["microns_per_pixel"]/mpp
            dim=(np.asarray(patch.shape[:2])*scalef).astype(int)[::-1]
            rgb=cv2.resize(patch[:,:,:3],dim,interpolation=cv2.INTER_AREA)
            image_key=str(mpp)+"_mpp"+("_150_buffer" if cropped_key.endswith("150_buffer") else "")
            library["images"][image_key]=rgb
            library["scalefactors"]["tissue_"+image_key+"_scalef"]=scalef
            if not cv2.imwrite(str(dest),cv2.cvtColor(rgb,cv2.COLOR_RGB2BGR)):
                raise IOError("Could not write scaled H&E image")
            return
    b2c.scaled_he_image(section,mpp=mpp,save_path=str(dest))

def mask(a,sd,b2c,key,image,model,existing,prob,nms):
    import numpy as np
    from scipy import sparse
    path=OUT/"labels"/(key+".npz")
    shape=png_shape(image)
    if existing:
        shutil.copyfile(existing,path)
    else:
        if a.block_size>min(shape) or a.block_size<=a.overlap+2*a.context:
            raise ValueError(f"Invalid --block-size for {key} image {shape}. Choose a grid multiple within the shorter side and greater than overlap plus twice the context.")
        sd.named_model(a,model)
        kw={"prob_thresh":prob}
        if nms is not None:
            kw["nms_thresh"]=nms
        b2c.stardist(str(image),str(path),stardist_model=model,block_size=a.block_size,
                     min_overlap=a.overlap,context=a.context,**kw)
    m=sparse.load_npz(path)
    if m.shape!=shape or not np.issubdtype(m.dtype,np.integer) or (m.data<0).any():
        raise ValueError(f"{key} mask must contain nonnegative integer labels in the generated image frame {shape}")
    return path

def original_counts(raw,obs,sample_map):
    """Stage original integer counts in gene order for Java's sparse rowsum."""
    import numpy as np
    import pandas as pd
    from scipy.io import mmwrite
    d=Path("raw")
    d.mkdir()
    table=pd.read_csv(sample_map,sep="\t",dtype={"barcode":str,"sample":str},keep_default_na=False)
    if list(table.columns)!=["barcode","sample","x","y"] or table.empty:
        raise ValueError("Expected nonempty sample-map with tab-separated barcode, sample, x, y")
    if table.duplicated(["barcode","sample"]).any() or (table[["barcode","sample"]]=="").any().any():
        raise ValueError("Sample-map requires unique sample/barcode pairs and nonblank identifiers")
    selected=raw.obs_names.get_indexer(table.barcode)
    if (selected<0).any():
        raise ValueError("Sample-map barcode absent from original raw count input: "+table.barcode.iloc[np.flatnonzero(selected<0)[0]])
    values=obs["labels_he_expanded"].reindex(table.barcode)
    with gzip.open(d/"bins.tsv.gz","wt",newline="") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(["barcode","sample","expanded_label","x","y"])
        for row,label in zip(table.itertuples(index=False),values,strict=True):
            if any(any(ch in v for ch in '\t\r\n"') for v in (row.barcode,row.sample)):
                raise ValueError("Sample names and barcodes must be plain TSV values")
            writer.writerow([row.barcode,row.sample,"NA" if pd.isna(label) else int(label),row.x,row.y])
    ids=raw.var["gene_ids"].astype(str).to_numpy() if "gene_ids" in raw.var else raw.var_names
    with gzip.open(d/"features.tsv.gz","wt") as f:
        for ident,name in zip(ids,raw.var_names,strict=True):
            if any(ch in str(ident)+str(name) for ch in "\t\r\n"):
                raise ValueError("Feature IDs and names must be plain TSV values")
            f.write(f"{ident}\t{name}\tGene Expression\n")
    genes=raw.X[selected,:].T.tocsr()
    genes.sum_duplicates()
    genes.eliminate_zeros()
    genes.sort_indices()
    with gzip.open(d/"matrix.mtx.gz","wb") as f:
        mmwrite(f,genes.astype("int64"),field="integer",symmetry="general")

def analyze(a,sd):
    edition="0.3.0" if a.profile=="adrenal" else "0.3.2"
    versions=sd.dependencies(edition)
    import bin2cell as b2c
    import numpy as np
    import scanpy as sc
    from scipy import sparse
    OUT.mkdir()
    (OUT/"labels").mkdir()
    (OUT/"images").mkdir()
    mpp=0.5 if a.profile=="adrenal" else 0.38
    if a.input:
        raw=sc.read_h5ad(a.input)
    else:
        raw=b2c.read_visium(str(a.visium_dir),source_image_path=str(a.image),spaceranger_image_path=a.spatial_images)
    if not raw.obs_names.is_unique or len(raw.uns.get("spatial",{}))!=1:
        raise ValueError("Supply unique raw bin barcodes from one capture area")
    if not sparse.issparse(raw.X):
        raise ValueError("Supply sparse raw UMI counts")
    raw.X=raw.X.tocsr()
    if np.any(~np.isfinite(raw.X.data)) or np.any(raw.X.data<0) or np.any(raw.X.data!=np.floor(raw.X.data)):
        raise ValueError("Expected finite nonnegative integer raw UMI counts")
    raw.var_names_make_unique()
    library=next(iter(raw.uns["spatial"].values()))
    library.setdefault("metadata",{})["source_image_path"]=str(a.image)
    section=raw.copy() if a.profile=="adrenal" else raw
    input_shape=list(section.shape)
    sc.pp.filter_genes(section,min_cells=3)
    sc.pp.filter_cells(section,min_counts=1)
    if min(section.shape)<2:
        raise ValueError("Insufficient bins or genes after study filtering")
    original_dimensions=section.shape
    he=OUT/"images/he.png"
    is_lung=a.profile=="lung"
    cropped_key="spatial_cropped_150_buffer" if is_lung else "spatial_cropped"
    scaled_he(b2c,section,a.image,mpp,he,cropped_key)
    b2c.destripe(section)
    if not np.isfinite(section.X.data).all():
        raise ValueError("Destriping produced nonfinite counts")
    he_mask=mask(a,sd,b2c,"he",he,"2D_versatile_he",a.he_labels,0.1 if is_lung else 0.01,0.1 if is_lung else None)
    b2c.insert_labels(section,labels_npz_path=str(he_mask.absolute()),basis="spatial",spatial_key=cropped_key,mpp=mpp,labels_key="labels_he")
    kw={"algorithm":"volume_ratio"} if is_lung else {}
    b2c.expand_labels(section,labels_key="labels_he",expanded_labels_key="labels_he_expanded",**kw)
    note=[]
    paths=section.uns["bin2cell"]["labels_npz_paths"]
    paths["labels_he"]="labels/he.npz"
    if is_lung:
        rows,cols=map(int,a.array_shape.split(","))
        for name,n in (("array_row",rows),("array_col",cols)):
            v=section.obs[name].to_numpy()
            if v.min()<0 or v.max()>=n or np.any(v!=np.floor(v)):
                raise ValueError(f"{name} outside declared array extent {n}")
        b2c.check_array_coordinates(section,row_max=rows-1,col_max=cols-1)
        gex=OUT/"images/expression.png"
        b2c.grid_image(section,"n_counts_adjusted",mpp=mpp,sigma=5,save_path=str(gex))
        other=mask(a,sd,b2c,"expression",gex,"2D_versatile_fluo",a.gex_labels,0.1,0.1)
        b2c.insert_labels(section,labels_npz_path=str(other.absolute()),basis="array",mpp=mpp,labels_key="labels_gex")
        b2c.salvage_secondary_labels(section)
        paths["labels_gex"]="labels/expression.npz"
        cells=b2c.bin_to_cell(section,labels_key="labels_joint",spatial_keys=["spatial",cropped_key])
        cells.write_h5ad(OUT/"cells.h5ad",compression="gzip")
        note.append("Lung cells.h5ad sums destriped expression. Assignments include the primary/secondary source. Confirm array origin and extent when using a cropped capture area.")
    else:
        original_counts(raw,section.obs,a.sample_map)
        note.append("Adrenal cells-mex sums original raw counts for the supplied sample map using expanded H&E labels. Its coordinates are means of the supplied study x and y columns. Zero labels are excluded.")
    fields=["labels_he","labels_he_expanded"]+(["labels_gex","labels_joint","labels_joint_source"] if is_lung else [])
    section.obs[fields].to_csv(OUT/"assignments.tsv.gz",sep="\t",index_label="barcode")
    section.write_h5ad(OUT/"bins.h5ad",compression="gzip")
    info=dict(profile=a.profile,versions=versions,input_bins=input_shape[0],input_features=input_shape[1],retained_bins=original_dimensions[0],
              retained_features=original_dimensions[1],mpp=mpp,he_shape_yx=png_shape(he),he_nucleus_bins=int((section.obs.labels_he>0).sum()),
              he_expanded_bins=int((section.obs.labels_he_expanded>0).sum()),he_mask="supplied" if a.he_labels else "upstream StarDist",
              masked_inputs_require_registered_coordinate_frame=True)
    if is_lung:
        info.update(expression_shape_yx=png_shape(gex),array_shape=[rows,cols],cells=cells.n_obs,
                    secondary_cells=int((cells.obs.labels_joint_source=="secondary").sum()),expression_mask="supplied" if a.gex_labels else "upstream StarDist",
                    expression_value="n_counts_adjusted",sigma=5)
    if a.he_labels or a.gex_labels:
        note.append("A supplied mask was reused. Check that its origin, scale and orientation match the corresponding generated image.")
    (OUT/"summary.json").write_text(json.dumps(info,indent=2)+"\n")
    return "\n".join(note)

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--profile",required=True)
    for key in ("input","visium-dir","spatial-images","image","he-labels","gex-labels","models","sample-map"):
        p.add_argument("--"+key,type=Path)
    p.add_argument("--array-shape",default="3350,3350")
    p.add_argument("--block-size",type=int,default=4096)
    p.add_argument("--overlap",type=int,default=128)
    p.add_argument("--context",type=int,default=128)
    a=p.parse_args()
    sd=sibling()
    try:
        note=analyze(a,sd)
        status=0
    except sd.Unavailable as e:
        note=str(e);status=3
    except Exception as e:
        traceback.print_exc()
        note=f"{type(e).__name__}: {e}";status=2
    Path("notice.txt").write_text(note+"\n")
    return status

if __name__=="__main__":
    sys.exit(main())
