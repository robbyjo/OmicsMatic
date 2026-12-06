"""Recover every retained per-gene count on the published facial bin-50 grid."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

DIGEST="021c2497955e7ce706e90f4c5c5e04f351c1a7ba987b528160a48b9ea768328f"


def write_counts(a):
    h=hashlib.sha256()
    with a.h5ad.open("rb") as source:
        for piece in iter(lambda:source.read(1024*1024),b""):h.update(piece)
    assert h.hexdigest()==DIGEST
    with h5py.File(a.h5ad) as f, gzip.open(a.gem,"xt",compresslevel=1) as out:
        x=f["X"];ptr=x["indptr"][:];genes=f["var/_index"].asstr()[:]
        spots=f["obs/_index"][:].astype(np.uint64);lib=f["obs/total_counts"][:];features=f["obs/n_genes_by_counts"][:]
        mt=np.array([k.startswith("MT-") for k in genes]);mt_lib=f["obs/total_counts_mt"][:]
        xs=spots>>np.uint64(32);ys=spots&np.uint64(0xffffffff)
        assert len(set(zip(xs,ys)))==len(spots) and not np.any(xs%50) and not np.any(ys%50)
        out.write("#FileFormat=GEMv0.1\n#BinType=Bin\n#BinSize=50\n#OffsetX=0\n#OffsetY=0\ngeneID\tx\ty\tMIDCount\n")
        nnz=0;total=0;missing=0;omitted_genes=0;maxerr=0.;max_log_err=0.
        for i in range(0,len(spots),256):
            j=min(i+256,len(spots)); pp=ptr[i:j+1]-ptr[i]; widths=np.diff(pp);assert widths.min()>0
            indices=x["indices"][ptr[i]:ptr[j]];values=x["data"][ptr[i]:ptr[j]];exp=np.expm1(values)
            unit=np.minimum.reduceat(exp,pp[:-1]);ratio=exp/np.repeat(unit,widths);rounded=np.rint(ratio).astype(np.int64)
            error=float(np.max(np.abs(ratio-rounded)));maxerr=max(error,maxerr)
            counts=np.add.reduceat(rounded,pp[:-1]);delta=lib[i:j]-counts
            assert error<1e-9 and np.all(delta>=0) and np.all(2*counts>lib[i:j])
            assert np.array_equal(np.add.reduceat(rounded*mt[indices],pp[:-1]),mt_lib[i:j])
            reference=np.log1p(rounded*10000/np.repeat(counts,widths))
            logerr=float(abs(reference-values).max());max_log_err=max(max_log_err,logerr);assert logerr<1e-10
            data=pd.DataFrame({"geneID":genes[indices],"x":np.repeat(xs[i:j],widths),
                "y":np.repeat(ys[i:j],widths),"MIDCount":rounded})
            data.to_csv(out,sep="\t",header=False,index=False)
            nnz+=len(indices);total+=int(counts.sum());missing+=int(delta.sum());omitted_genes+=int((features[i:j]-widths).sum())
    result=dict(source_sha256=DIGEST,cells_or_bins=len(spots),source_features=len(genes),retained_nonzero=nnz,
                retained_molecules=total,published_qc_molecules_outside_retained_matrix=missing,
                released_feature_detections_outside_matrix=omitted_genes,max_inverse_residual=maxerr,
                max_forward_log_residual=max_log_err,all_mitochondrial_totals_equal=True,original_subbin_positions_available=False)
    assert (nnz,total,missing,omitted_genes)==(32841794,73530498,14215,10462)
    a.out.write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for n in ("h5ad","gem","out"):ap.add_argument("--"+n,type=Path,required=True)
    write_counts(ap.parse_args())
