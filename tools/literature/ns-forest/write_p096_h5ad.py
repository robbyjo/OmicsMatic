"""Write an AnnData object from the exact R sparse slots and make a reproducible study subset."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import anndata as ad
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix

TYPES = ("Oligo L1-6 OPALIN","Astro L1-6 FGFR3 SLC14A1","Micro L1-3 TYROBP")


def sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src,"sha256").hexdigest() if hasattr(hashlib,"file_digest") else streamed_sha(src)


def streamed_sha(src):
    h=hashlib.sha256()
    for chunk in iter(lambda: src.read(1024*1024),b""):
        h.update(chunk)
    return h.hexdigest()


def write(root):
    cells=pd.read_csv(root/"labels.tsv",sep="\t",dtype=str).set_index("cell_id",drop=True)
    features=(root/"genes.txt").read_text().splitlines()
    shape=tuple(int(v) for v in (root/"genes-by-cells.dim").read_text().splitlines())
    assert shape==(len(features),len(cells)) and len(set(features))==len(features) and cells.index.is_unique
    x=np.fromfile(root/"x.f64le",dtype="<f8")
    i=np.fromfile(root/"i.i32le",dtype="<i4")
    p=np.fromfile(root/"p.i32le",dtype="<i4")
    matrix=csr_matrix((x,i,p),shape=shape[::-1])
    assert matrix.has_sorted_indices and len(x)==len(i)==p[-1] and len(p)==len(cells)+1
    cells["MTG_annotation_log_normalised"]=cells["subtype"]
    data=ad.AnnData(matrix,obs=cells,var=pd.DataFrame(index=features))
    output=root/"source-rna-data.h5ad"
    data.write_h5ad(output)
    write_slice(root,data)


def write_slice(root,data):
    cells=data.obs
    with gzip.open(root/"published-marker-expression.tsv.gz","rt") as f:
        marker_names=f.readline().rstrip("\n").split("\t")[1:]
    groups=cells["subtype"].str.replace("_"," ",regex=False)
    indices=[]
    for target in TYPES:
        for donor in cells["donor"].drop_duplicates():
            indices.extend(cells.index[(groups==target)&(cells["donor"]==donor)][:8])
    assert len(indices)==len(set(indices)) and all((groups.loc[indices]==t).sum()>=6 for t in TYPES)
    slice_=data[indices,marker_names].copy()
    sample=root/"three-subtype-published-marker-slice.h5ad"
    slice_.write_h5ad(sample)
    reread=ad.read_h5ad(sample)
    assert np.array_equal(reread.X.toarray(),slice_.X.toarray()) and list(reread.obs_names)==indices
    receipt=dict(status="PASS",public_accession="GSE280569",assay="RNA",slot="data",age_source=sorted(cells["age"].unique().tolist()),
        source_cohort_nuclei=len(cells),source_rna_features=data.n_vars,slice_nuclei=len(indices),
        slice_features=len(marker_names),slice_sha256=sha(sample),subtype_counts=groups.loc[indices].value_counts().to_dict(),
        selection="Up to the first eight cells per original donor and each of the three named subtypes, retaining the deposited normalized RNA/data values for the union of published minimal markers.")
    (root/"three-subtype-slice.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument("cohort_directory",type=Path)
    parser.add_argument("--slice-only",action="store_true")
    args=parser.parse_args()
    if args.slice_only:
        write_slice(args.cohort_directory,ad.read_h5ad(args.cohort_directory/"source-rna-data.h5ad"))
    else:
        write(args.cohort_directory)
