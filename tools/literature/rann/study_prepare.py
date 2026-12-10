"""Prepare deidentified coordinate-only inputs from public P051 cell centroids and spots. All barcode and expression arrays stay local."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import h5py
import numpy as np
import pyarrow.parquet as pq

def write_panel(path,points,rows,prefix):
    if not np.isfinite(points).all() or len(rows)!=len(points):raise ValueError("Invalid coordinates")
    with path.open("x") as f:
        f.write("id\tx\ty\n")
        for idx,(x,y) in zip(rows,points):
            f.write(f"{prefix}{int(idx)+1:07d}\t{x:.17g}\t{y:.17g}\n")
    return dict(rows=len(points),unique_coordinates=len(np.unique(points,axis=0)),
                bytes=path.stat().st_size,sha256=hashlib.sha256(path.read_bytes()).hexdigest())

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--receipt",type=Path,required=True);a=p.parse_args();s=a.sources
    a.out.mkdir(exist_ok=False)
    grid=pq.ParquetFile(s/"human_grid.parquet");in_tissue=0;landmarks=[]
    axes=["array_row","array_col","pxl_row_in_fullres","pxl_col_in_fullres","in_tissue"]
    for batch in grid.iter_batches(batch_size=65536,columns=axes):
        values=np.column_stack([c.to_numpy() for c in batch.columns])
        in_tissue+=int(values[:,-1].sum())
        landmarks.append(values[::997,:4])
    landmarks=np.vstack(landmarks)
    layout=np.column_stack([landmarks[:,:2],np.ones(len(landmarks))])
    transform=np.linalg.lstsq(layout,landmarks[:,2:],rcond=None)[0]
    scales=json.loads((s/"human_scale.json").read_bytes())
    panels={}
    with h5py.File(s/"human_h5ad.h5ad") as h:
        coord=h["obsm/spatial"][:];crop=h["obsm/spatial_cropped_150_buffer"][:]
        n=len(coord);rows=np.arange(n)
        g=h["obs/labels_joint_source"];classes=g["categories"][:].astype(str);label=classes[g["codes"][:]]
        primary=label=="primary"
        if set(classes)!={"primary","secondary"}:raise ValueError("Unrecognized segmentation annotation")
        panels["human-all"]=write_panel(a.out/"human-all.tsv",coord,rows,"C")
        panels["human-primary"]=write_panel(a.out/"human-primary.tsv",coord[primary],rows[primary],"C")
        predicted=np.column_stack([h["obs/array_row"][:],h["obs/array_col"][:],np.ones(n)])@transform
        err=predicted[:,::-1]-coord
        areas=h["obs/bin_count"][:]*scales["bin_size_um"]**2
        xp=h["X"];indptr=xp["indptr"][:];genes=np.char.upper(h["var/_index"][:].astype(str))
        mito=np.char.startswith(genes,"MT-")
        totals=np.zeros(n);features=np.zeros(n,dtype=int);mt=np.zeros(n)
        for start in range(0,n,2048):
            end=min(n,start+2048);lo=int(indptr[start]);hi=int(indptr[end]);vals=xp["data"][lo:hi]
            ix=xp["indices"][lo:hi];row=np.repeat(np.arange(end-start),np.diff(indptr[start:end+1]))
            if not np.isfinite(vals).all() or np.any(vals<0):raise ValueError("Nonfinite or negative observed value")
            totals[start:end]=np.bincount(row,weights=vals,minlength=end-start)
            features[start:end]=np.bincount(row,weights=vals>0,minlength=end-start)
            mt[start:end]=np.bincount(row,weights=vals*mito[ix],minlength=end-start)
        kept=primary & (totals>=10) & (features>=10) & (areas>=8) & (mt<=.15*totals)
        panels["human-first-pass"]=write_panel(a.out/"human-first-pass.tsv",coord[kept],rows[kept],"C")
        meta=dict(centroids=n,primary_detected=int(primary.sum()),secondary_detected=int((~primary).sum()),
                  unique_spatial_coordinates=len(np.unique(coord,axis=0)),
                  obs_columns=list(h["obs"]),obsm=list(h["obsm"]),obsp=list(h["obsp"]),
                  centroid_projection_max_abs_xy_pixels=np.abs(err).max(axis=0).tolist(),
                  centroid_projection_rms_xy_pixels=np.sqrt((err**2).mean(axis=0)).tolist(),
                  crop_translation_xy_min=(coord-crop).min(axis=0).tolist(),crop_translation_xy_max=(coord-crop).max(axis=0).tolist(),
                  first_pass=dict(positive_gene_min=10,counts_min=10,area_um2_min=8,
                                  area_assumption="Four square micrometres per 2-um bin; area is not an explicit source field.",
                                  maximum_mito_fraction=.15,mitochondrial_features=int(mito.sum()),output_cells=int(kept.sum()),
                                  limitation="This partial reconstruction uses deposited destriped X and primary labels. Clinical grouping, the paper's second-stage outlier decision, cell-type labels and final post-QC cohort were not supplied."))
    with (s/"mouse_positions.csv").open() as f:mouse=list(csv.reader(f))
    if any(len(row)!=6 for row in mouse):raise ValueError("Expected Space Ranger six-column position file")
    selected=np.array([i for i,row in enumerate(mouse) if row[1]=="1"])
    mousexy=np.array([[float(mouse[i][5]),float(mouse[i][4])] for i in selected])
    panels["mouse-healthy"]=write_panel(a.out/"mouse-healthy.tsv",mousexy,selected,"S")
    output=dict(status="PASS",human=meta,raw_grid_bins=grid.metadata.num_rows,raw_grid_in_tissue=in_tissue,
                raw_grid_schema=grid.schema.names,raw_grid_anchors=len(landmarks),
                coordinate_units="Full-resolution image column (x) and row (y) in pixels, verified independently against deposited bin positions.",
                human_microns_per_fullres_pixel=scales["microns_per_pixel"],cutoff_250_pixels_um=250*scales["microns_per_pixel"],
                mouse_total_spots=len(mouse),mouse_in_tissue=int(len(selected)),panels=panels,
                id_convention="A generic identifier derived from the original row retains ordering within each stage and contains no patient or barcode identifier.")
    with a.receipt.open("x") as f:json.dump(output,f,indent=2);f.write("\n")
if __name__=="__main__":main()
