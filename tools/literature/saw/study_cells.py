"""Independent sparse counts of three original GEO cell matrices and all matched cells in the published atlas."""
import argparse
import csv
import json
from pathlib import Path

import h5py
import numpy as np
from scipy import sparse

DONORS={"GSM8874476":"Female 20 years","GSM8874477":"Male 13 years","GSM8874478":"Male 40 years"}


def counts(g):
    assert g.attrs["encoding-type"]=="csr_matrix"
    m=sparse.csr_matrix((g["data"][:],g["indices"][:],g["indptr"][:]),shape=tuple(g.attrs["shape"]))
    m.sum_duplicates();m.eliminate_zeros();m.sort_indices()
    return m


def frame(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))


def compare_export(path, raw):
    """Read all COO rows, count duplicates and compare the complete sparse matrices."""
    import pandas as pd
    rows=np.empty(raw.nnz,dtype=np.int32)
    columns=np.empty(raw.nnz,dtype=np.int32)
    values=np.empty(raw.nnz,dtype=np.int64)
    offset=0
    for chunk in pd.read_csv(path,sep="\t",chunksize=400_000):
        assert list(chunk)==["cell_index","gene_index","umi_count"]
        end=offset+len(chunk)
        assert end<=raw.nnz
        rows[offset:end]=chunk.cell_index;columns[offset:end]=chunk.gene_index
        values[offset:end]=chunk.umi_count
        offset=end
    reconstructed=sparse.coo_matrix((values[:offset],(rows[:offset],columns[:offset])),shape=raw.shape).tocsr()
    differences=int((reconstructed!=raw).nnz)
    duplicates=int(offset-reconstructed.nnz)
    return dict(exported_rows=offset,expected_nonzero=raw.nnz,duplicate_coordinates=duplicates,
                different_counts=differences,passed=offset==raw.nnz and duplicates==0 and differences==0)


def evaluate(acc, path, atlas, native):
    with h5py.File(path) as f,h5py.File(atlas) as a:
        g=f["X"];raw=counts(g)
        assert np.isfinite(raw.data).all() and np.all(raw.data>0) and np.array_equal(raw.data,np.rint(raw.data))
        raw=raw.astype(np.int64);genes=f["var/_index"].asstr()[:];ids=f["obs/_index"].asstr()[:]
        assert len(set(genes))==len(genes) and len(set(ids))==len(ids)
        xy=f["obsm/spatial"][:]; xcol=f["obs/x"][:]; ycol=f["obs/y"][:]
        assert np.array_equal(xy[:,0],xcol) and np.array_equal(xy[:,1],ycol)
        genecount=np.asarray(raw.sum(axis=0)).ravel();cellcount=np.asarray(raw.sum(axis=1)).ravel()
        calls=raw.getnnz(axis=1);genedetect=raw.getnnz(axis=0)
        assert cellcount.sum()==genecount.sum()
        result=dict(accession=acc,shape=list(raw.shape),storage_dtype=str(g["data"].dtype),matrix="X",encoding="csr_matrix",
            raw_positive_entries=int(raw.nnz),total_umi=int(cellcount.sum()),zero_expression_cells=int(sum(calls==0)),
            repeated_cell_ids=len(ids)-len(set(ids)),coincident_centres=len(ids)-len(np.unique(xy,axis=0)),
            spatial_coordinates_match_obs=True,source_count_qc={})
        for key,observed in (("nCount_Spatial",cellcount),("nFeature_Spatial",calls)):
            if key in f["obs"]:
                result["source_count_qc"][key]=int(np.count_nonzero(observed!=f["obs/"+key][:]))
        sample=a["obs/Samples"];labels=sample["categories"].asstr()[:][sample["codes"][:]]
        selected=np.flatnonzero(labels==DONORS[acc]);age=a["obs/_index"].asstr()[:]
        gids={s:i for i,s in enumerate(ids)};target_names=[age[i].split("_",1)[1] for i in selected]
        assert len(set(target_names))==len(target_names) and all(n in gids for n in target_names)
        included=np.array([gids[n] for n in target_names])
        rawidx={n:i for i,n in enumerate(genes)};ag=a["var/_index"].asstr()[:];pairs=[(i,rawidx[n]) for i,n in enumerate(ag) if n in rawidx]
        aa,bb=zip(*pairs)
        a_counts=a["obs/nCount_RNA"][:];a_features=a["obs/nFeature_RNA"][:]
        total=int(len(selected));measure=dict(atlas_cells=total,all_atlas_cell_ids_matched=True,common_genes=len(aa),
            matrix_entries_including_zeros=total*len(aa),different_counts=0,source_positive_common=0,
            atlas_positive_common=0,max_count_difference=0,max_inverse_normalization_residual=0.,
            exact_whole_axis_umi_cells=int(np.count_nonzero(cellcount[included]==a_counts[selected])),
            exact_whole_axis_detection_cells=int(np.count_nonzero(calls[included]==a_features[selected])))
        enc=np.array(target_names,dtype=np.uint64)
        decoded=np.column_stack([enc>>np.uint64(32),enc & np.uint64(0xffffffff)])
        measure["coordinates_matching_packed_cell_ids"]=int(np.all(decoded==xy[included],axis=1).sum())
        offset={"GSM8874476":None,"GSM8874477":20000,"GSM8874478":25000}[acc]
        expected=decoded if offset is None else np.column_stack([decoded[:,1],offset-decoded[:,0].astype(np.int64)])
        viewname="X_"+DONORS[acc].replace(" ","_")
        measure["atlas_display_coordinates_matching_transformed_centres"]=int(np.all(expected==a["obsm/"+viewname][:][selected],axis=1).sum())
        # Slice donor rows from a single sparse index. The original atlas layout interleaves donors.
        full=counts(a["X"])
        for start in range(0,len(selected),512):
            sub=selected[start:start+512];vals=full[sub].copy()
            width=np.diff(vals.indptr);assert min(width)>0
            exp=np.expm1(vals.data);size=np.add.reduceat(exp,vals.indptr[:-1]);scales=a_counts[sub]/size
            integer=exp*np.repeat(scales,width);rounded=np.rint(integer)
            err=float(np.abs(rounded-integer).max());assert err<1e-8
            measure["max_inverse_normalization_residual"]=max(measure["max_inverse_normalization_residual"],err)
            vals.data=rounded.astype(np.int64);actual=vals[:,aa];oracle=raw[included[start:start+512]][:,bb]
            delta=actual-oracle;delta.eliminate_zeros()
            measure["different_counts"]+=int(delta.nnz);measure["source_positive_common"]+=int(oracle.nnz)
            measure["atlas_positive_common"]+=int(actual.nnz)
            if delta.nnz:measure["max_count_difference"]=max(measure["max_count_difference"],int(np.abs(delta.data).max()))
        result["independent_atlas"]=measure
        if native:
            cs=frame(native/"cells.tsv");gs=frame(native/"genes.tsv")
            assert len(cs)==len(ids) and len(gs)==len(genes)
            mismatch={}
            for key,expected,cast in [("cell_index",np.arange(len(ids)),int),("cell_id",ids,str),
                     ("x",xy[:,0],float),("y",xy[:,1],float),("detected_genes",calls,int),("umi_count",cellcount,int)]:
                mismatch[key]=int(np.count_nonzero(expected!=np.array([cast(row[key]) for row in cs])))
            for key,expected,cast in [("gene_index",np.arange(len(genes)),int),("gene_id",genes,str),
                        ("detected_cells",genedetect,int),("umi_count",genecount,int)]:
                mismatch["genes_"+key]=int(np.count_nonzero(expected!=np.array([cast(row[key]) for row in gs])))
            result["native"]={"cell_rows":len(cs),"gene_rows":len(gs),"different_values":mismatch,"passed":not any(mismatch.values())}
            matrix=native/"expression.tsv.gz"
            if matrix.exists():
                result["native"]["complete_sparse_export"]=compare_export(matrix,raw)
        return result


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("--accession",choices=DONORS,required=True)
    for n in ("h5ad","atlas","out"):ap.add_argument("--"+n,type=Path,required=True)
    ap.add_argument("--native",type=Path);a=ap.parse_args()
    with a.out.open("x") as output:
        json.dump(evaluate(a.accession,a.h5ad,a.atlas,a.native),output,indent=2);output.write("\n")
