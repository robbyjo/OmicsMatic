"""Tabulate stated, independent marker definitions in the six original P228 RNA matrices.

Only measured human observational data are used. Run privately. No patient or cell-level
products are intended for public distribution. Where explicitly requested, the download
mode retrieves only the six original public expression H5 files, and no ATAC or raw reads.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
from pathlib import Path

import h5py
import numpy as np
import requests
from scipy.sparse import csc_matrix


BASE = "https://ftp.ncbi.nlm.nih.gov/geo/"
FILES = {
  "CTRL1": "samples/GSM8942nnn/GSM8942870/suppl/GSM8942870_CTRL1_B2_filtered_feature_bc_matrix.h5",
  "CTRL2": "series/GSE295nnn/GSE295166/suppl/GSE295166_CTRL2_B1_filtered_feature_bc_matrix.h5",
  "CTRL3": "series/GSE295nnn/GSE295166/suppl/GSE295166_CTRL3_B1_filtered_feature_bc_matrix.h5",
  "SMS1": "samples/GSM8942nnn/GSM8942871/suppl/GSM8942871_SMS1_B2_filtered_feature_bc_matrix.h5",
  "SMS2": "series/GSE295nnn/GSE295166/suppl/GSE295166_SMS2_B1_filtered_feature_bc_matrix.h5",
  "SMS3": "samples/GSM8942nnn/GSM8942872/suppl/GSM8942872_SMS3_B2_filtered_feature_bc_matrix.h5",
}
MARKERS = ["TOP2A","MKI67","GLI3","VIM","TNC"]
S6 = dict(zip(FILES, [4835, 6136, 7579, 11004, 6558, 6207]))


def handle(root, sample, get):
    spec=FILES[sample]
    original=root/"original"
    original.mkdir(mode=0o700,exist_ok=True)
    p=original/spec.split("/")[-1]
    if not p.exists():
        if not get: raise FileNotFoundError(p)
        temp=p.with_suffix(".partial")
        with requests.get(BASE+spec,stream=True,timeout=120) as r, temp.open("wb") as out:
            r.raise_for_status()
            for buf in r.iter_content(2<<20):
                out.write(buf)
            assert int(r.headers.get("Content-Length",temp.stat().st_size))==temp.stat().st_size
        os.replace(temp,p)
    with h5py.File(p,"r") as f:
        data=f["matrix"]
        names=np.asarray(data["features/name"].asstr()[:])
        feature=np.asarray(data["features/feature_type"].asstr()[:])
        gex=feature=="Gene Expression"
        counts=csc_matrix((data["data"][:],data["indices"][:],data["indptr"][:]),shape=tuple(data["shape"][:]))
        counts=counts[gex,:].tocsc()
        counts.eliminate_zeros()
        names=names[gex]
        totals=np.asarray(counts.sum(axis=0)).ravel()
        detected=np.diff(counts.indptr)
        mito=np.asarray(counts[np.char.startswith(names.astype(str),"MT-")].sum(axis=0)).ravel()
        minimum=np.divide(mito,totals,out=np.ones(len(totals),dtype=float),where=totals>0)
        marker={}
        for gene in MARKERS:
            pos=np.flatnonzero(names==gene)
            assert len(pos)==1,(sample,gene,len(pos))
            marker[gene]=counts[pos,:].toarray().ravel()>0
        barcode=list(data["barcodes"].asstr()[:])
        assert len(set(barcode))==counts.shape[1]
    meta={"sample":sample,"condition":"Ctrl" if sample.startswith("CTRL") else "SMS",
          "chemistry":"RNA_ATAC" if sample in ["CTRL2","CTRL3","SMS2"] else "RNA_only"}
    strict=(detected>1000)&(minimum<=.05)
    filters={"qc_intersection": strict,"all_filtered_barcodes":np.ones(len(totals),dtype=bool),
             "qc_literal_and_exclusion":~((detected<=1000)&(minimum>.05))}
    context={"source_url":BASE+spec,"bytes":p.stat().st_size,"sha256":hashlib.sha256(p.read_bytes()).hexdigest(),
             "genes":len(names),"barcodes":len(totals),"S6_label":S6[sample],
             "selected_by_filter":{k:int(m.sum()) for k,m in filters.items()}}
    target=root/"private"
    target.mkdir(exist_ok=True,mode=0o700)
    rows={}
    rg=marker["GLI3"]|marker["VIM"]|marker["TNC"]
    for scheme,cycling in [("both",marker["TOP2A"]&marker["MKI67"]),("either",marker["TOP2A"]|marker["MKI67"])]:
        ctype=np.choose(2*cycling.astype(int)+rg.astype(int),
                        ["other","RG_markers_only","cycling_markers_only","cycling_and_RG_markers"])
        for label,mask in filters.items():
            design=label+"-"+scheme
            rows[design]=[{**meta,"cell_group":g,"count":int(np.sum(mask&(ctype==g)))} for g in
                          ["other","RG_markers_only","cycling_markers_only","cycling_and_RG_markers"]]
            if design=="qc_intersection-both":
                with (target/(sample+"-cells.tsv")).open("w",newline="") as out:
                    writer=csv.writer(out,delimiter="\t",lineterminator="\n")
                    writer.writerow(["cell","sample","cell_group","condition","chemistry"])
                    for i in np.flatnonzero(mask):writer.writerow([sample+"_"+barcode[i],sample,ctype[i],meta["condition"],meta["chemistry"]])
    return sample,context,rows


def run(root,get):
    items=list(ThreadPoolExecutor(max_workers=3).map(lambda s:handle(root,s,get),FILES))
    for design in items[0][2]:
        with (root/"private"/(design+".tsv")).open("w",newline="") as out:
            writer=csv.DictWriter(out,fieldnames=["sample","cell_group","count","condition","chemistry"],
                                  delimiter="\t",lineterminator="\n")
            writer.writeheader()
            for _,_,tabs in items:
                writer.writerows(tabs[design])
    with (root/"private/cells.tsv").open("wb") as dest:
        for i,s in enumerate(FILES):
            with (root/"private"/(s+"-cells.tsv")).open("rb") as f:
                header=f.readline()
                if i==0:dest.write(header)
                for buf in iter(lambda:f.read(1<<20),b""):dest.write(buf)
    context={s:info for s,info,_ in items}
    (root/"private/matrices.json").write_text(json.dumps(context,indent=2)+"\n")
    print({k:{s:v["selected_by_filter"][k] for s,v in context.items()} for k in context["CTRL1"]["selected_by_filter"]})


if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("stage",type=Path)
    a.add_argument("--download",action="store_true")
    q=a.parse_args()
    run(q.stage.resolve(),q.download)
