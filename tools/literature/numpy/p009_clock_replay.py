"""Replay the authors' spatial_smooth_all clock on one released whole-coronal cell type."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import anndata
import h5py
import numpy as np
import pandas as pd


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda:stream.read(1<<20),b""):
            h.update(block)
    return h.hexdigest()


def replay(args):
    refs={
        "P009-coronal-T-cell.h5":"1c0e61c35764922b167f4674bb68e01dc8705790ec22387c3607c2132d0d0e37",
        "P009-coronal-OPC.h5":"c84176c23d4eccb49237706a5ab0a00b25294b20a89ea28f83ff85a7d605f442",
    }
    if sha(args.h5)!=refs[args.h5.name]:
        raise ValueError("Public input SHA-256 differs")
    from importlib.metadata import version
    needed={"anndata":"0.8.0","numpy":"1.22.4","scikit-learn":"1.2.2","scanpy":"1.9.3","squidpy":"1.2.3"}
    actual={k:version(k) for k in needed}
    if actual!=needed:raise ValueError(f"Environment differs from study environment: {actual}")
    root=args.out.resolve()
    root.mkdir(exist_ok=False)
    run=root/"scripts"/"train";run.mkdir(parents=True)
    data=root/"data";data.mkdir()
    result=root/"results"/"clocks"/"anndata";result.mkdir(parents=True)
    for filename in ["cv_train_clock.py","clock_preprocessing.py","spatial_propagation.py"]:
        shutil.copyfile(args.source/filename,(run if filename=="cv_train_clock.py" else root)/filename)
    with h5py.File(args.h5) as h5:
        row=h5["source_row"][:]
        if not np.all(np.diff(row)>0):raise ValueError("Expected original public cell order")
        obs=pd.DataFrame({k:h5[k].asstr()[:] for k in ["mouse_id","celltype","cohort"]},index=row.astype(str))
        for k in ["age","volume","center_x","center_y"]:obs[k]=h5[k][:]
        a=anndata.AnnData(X=h5["X"][:],dtype="float64",obs=obs,var=pd.DataFrame(index=h5["genes"].asstr()[:]))
        a.obsm["spatial"]=h5["spatial"][:]
        a.write_h5ad(data/"integrated_aging_coronal_celltyped_regioned_raw.h5ad")
    with (root/"source.log").open("x") as log:
        subprocess.run([sys.executable,"-B",str(run/"cv_train_clock.py"),"spatial_smooth_all"],cwd=run,stdout=log,stderr=log,check=True)
    trained=anndata.read_h5ad(result/"lasso_loocv_predicted_age_correlation_n30_spatialsmoothonsmooth_alpha08_nneigh20.h5ad")
    obs=trained.obs[["mouse_id","age","celltype","predicted_age"]].copy()
    if any(~np.isfinite(obs["predicted_age"])):raise ValueError("Missing held-out prediction")
    obs.index.name="source_row"
    obs.to_csv(root/"cell-predictions.tsv",sep="\t")
    median=obs.groupby("mouse_id",observed=True)[["age","predicted_age"]].median().sort_values("age")
    series=str(obs.iloc[0]["celltype"])
    median.insert(0,"series",series)
    median.rename(columns={"age":"x","predicted_age":"y"}).to_csv(root/"points.tsv",sep="\t",index=False)
    with args.figure_points.open() as stream:
        published={float(row["x"]):float(row["y"]) for row in csv.DictReader(stream,delimiter="\t") if row["series"]==series.replace("T-cell","T cell")}
    ages=median["age"].to_numpy()
    if set(published)!=set(ages):
        raise ValueError(f"Figure age labels differ: {series}")
    ys=median["predicted_age"].to_numpy()
    drawn=np.array([published[x] for x in ages])
    report=dict(status="PASS",celltype=series,cells=len(obs),mice=len(median),genes=trained.n_vars,
                versions=actual,maximum_absolute_mouse_median_difference_months=float(np.max(abs(ys-drawn))),
                mean_absolute_mouse_median_difference_months=float(np.mean(abs(ys-drawn))),
                original_polyfit=np.polyfit(ages,ys,1).tolist(),figure_polyfit=np.polyfit(ages,drawn,1).tolist(),
                original_r=float(np.corrcoef(ages,ys)[0,1]),figure_r=float(np.corrcoef(ages,drawn)[0,1]),
                original_points_sha256=sha(root/"points.tsv"),predictions_sha256=sha(root/"cell-predictions.tsv"))
    (root/"replay.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ["h5","source","figure-points","out"]:
        parser.add_argument("--"+key,type=Path,required=True)
    replay(parser.parse_args())
