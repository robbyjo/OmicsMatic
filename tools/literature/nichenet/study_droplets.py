"""Reconstruct the measurable count/mitochondrial QC subset for one genuine mouse control."""
import argparse
import csv
import gzip
import json
from pathlib import Path

import h5py
import numpy as np
from scipy import sparse
from scipy.io import mmwrite


def string_array(dataset):
    return [x.decode() for x in dataset[:]]


def main(stage):
    d = stage / "analysis" / "observed-control"
    d.mkdir(exist_ok=True)
    with h5py.File(next((stage/"refs").glob("GSM9356339*matrix.h5"))) as h5:
        m = h5["matrix"]
        mat = sparse.csc_matrix((m["data"][:],m["indices"][:],m["indptr"][:]),shape=m["shape"][:])
        ids = string_array(m["features/id"])
        names = string_array(m["features/name"])
        ftype = string_array(m["features/feature_type"])
        barcodes = string_array(m["barcodes"])
    assert set(ftype) == {"Gene Expression"} and len(ids) == len(set(ids))
    totals = np.asarray(mat.sum(axis=0)).ravel()
    mito = np.asarray(mat[[x.lower().startswith("mt-") for x in names], :].sum(axis=0)).ravel()
    keep = np.flatnonzero((totals >= 500) & (totals <= 25000) & (100*mito.astype(float) <= 5*totals))
    selected = mat[:,keep]
    with gzip.open(d/"matrix.mtx.gz","wb",compresslevel=1) as f:
        mmwrite(f,selected,field="integer",symmetry="general")
    with (d/"features.tsv").open("w") as f:
        for row in zip(ids,names,ftype):
            f.write("\t".join(row)+"\n")
    (d/"barcodes.tsv").write_text("".join(barcodes[i]+"\n" for i in keep))
    detected = np.asarray((selected>0).sum(axis=1)).ravel()
    with (d/"direct-detection.tsv").open("w") as f:
        f.write("gene\tdetected_cells\tselected_cells\n")
        for gene,n in zip(ids,detected):
            f.write(f"{gene}\t{n}\t{len(keep)}\n")
    (d/"design.json").write_text(json.dumps(dict(accession="GSM9356339",sample="K01-00d-D",
        sample_type="uninjured mouse, mixed single-nucleus control",
        input_droplets=len(barcodes),features=len(ids),qualified_droplets=len(keep),
        molecules=int(selected.sum()),nonzero=int(selected.nnz),detection_cutoff=.1,
        scope="Original measurable library-size/mitochondrial filters only; no Scrublet, global gene screen or unpublished subcluster identities. The ten-percent threshold is an independent software check."),indent=2)+"\n")


if __name__ == "__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path)
    main(p.parse_args().stage)
