"""Compare complete CellBin arrays, independent mask counts and released historical centres."""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
import tifffile

from study_cells import compare_export
from scipy import sparse


def verify_native(group, path):
    c=group["cell"][:];g=group["gene"][:];e=group["cellExp"][:]
    row=np.repeat(np.arange(len(c)),c["geneCount"].astype(np.int64))
    assert len(row)==len(e)
    raw=sparse.coo_matrix((e["count"].astype(np.int64),(row,e["geneID"])),shape=(len(c),len(g))).tocsr()
    cs=pd.read_csv(path/"cells.tsv",sep="\t");gs=pd.read_csv(path/"genes.tsv",sep="\t",keep_default_na=False)
    expected_cells=dict(cell_index=np.arange(len(c)),cell_id=c["id"],x=c["x"],y=c["y"],
                        detected_genes=raw.getnnz(axis=1),umi_count=np.asarray(raw.sum(axis=1)).ravel())
    names=np.char.decode(g["geneName"],"utf-8")
    expected_genes=dict(gene_index=np.arange(len(g)),gene_id=names,detected_cells=raw.getnnz(axis=0),
                        umi_count=np.asarray(raw.sum(axis=0)).ravel())
    assert len(cs)==len(c) and len(gs)==len(g)
    diff={**{"cell_"+k:int(np.count_nonzero(cs[k].values!=v)) for k,v in expected_cells.items()},
          **{"gene_"+k:int(np.count_nonzero(gs[k].values!=v)) for k,v in expected_genes.items()}}
    exported=compare_export(path/"expression.tsv.gz",raw)
    return dict(different_summary_values=diff,complete_sparse_export=exported,
                passed=not any(diff.values()) and exported["passed"])


def cells(original, packaged, native, historical, offset, interior, ids):
    with h5py.File(original) as a,h5py.File(packaged) as b:
        paths=[]
        a.visititems(lambda name,obj: paths.append(name) if isinstance(obj,h5py.Dataset) else None)
        bpaths=[]
        b.visititems(lambda name,obj: bpaths.append(name) if isinstance(obj,h5py.Dataset) else None)
        assert paths==bpaths
        comparison={}
        for name in paths:
            left,right=a[name],b[name]
            assert left.dtype==right.dtype and left.shape==right.shape
            comparison[name]=bool(np.array_equal(left[:],right[:]))
        c=a["cellBin/cell"][:];exp=a["cellBin/cellExp"][:]
        pos=np.column_stack([c["x"],c["y"]]).astype(np.int64)+offset
        tree=cKDTree(pos)
        distances,_=tree.query(historical[interior])
        matched={tuple(map(int,row)):i for i,row in enumerate(pos)}
        assert len(matched)==len(pos)
        present=[(i,matched[tuple(historical[i])]) for i in interior if tuple(historical[i]) in matched]
        equal=int(sum(ids[i]==c["expCount"][j] for i,j in present))
        return dict(cells=len(c),genes=len(a["cellBin/gene"]),cell_gene_records=len(exp),
            umi=int(exp["count"].sum()),genes_from_stored_cell_counts=int(np.sum(c["geneCount"],dtype=np.int64)),
            umi_from_stored_cell_counts=int(np.sum(c["expCount"],dtype=np.int64)),
            direct_and_packaged_datasets=comparison,all_dataset_values_exact=all(comparison.values()),
            native_summary=verify_native(a["cellBin"],native),
            historical_interior_cells=len(interior),historical_exact_centre_matches=len(present),
            historical_exact_centre_and_umi=equal,historical_within_10_pixels=int(sum(distances<=10)),
            median_nearest_centroid_distance=float(np.median(distances)))


def evaluate(a):
    run=json.loads((a.tile/"runs.json").read_text())
    crop=run["crop"];off=np.array([crop["x_start"],crop["y_start"]],dtype=np.int64)
    records=pd.read_csv(a.tile/"tile.gem.gz",comment="#",sep="\t")
    mask=tifffile.imread(a.mask)>0
    selected=mask[records.y.values,records.x.values]
    run["independent_mask_foreground"]=dict(gem_rows=int(sum(selected)),umi=int(records.MIDCount[selected].sum()),
                                            exon=int(records.ExonCount[selected].sum()))
    with h5py.File(a.h5ad) as f:
        xy=f["obsm/spatial"][:].astype(np.int64)
        totals=f["obs/nCount_Spatial"][:]
    rel=xy-off;interior=np.flatnonzero(np.all((rel>=64)&(rel<np.array([crop["width"],crop["height"]])-64),axis=1))
    subdir="packaged-unadjusted" if run["direct_adjust_exit"] else "packaged-adjusted"
    original=a.tile/"direct.cellbin.gef"
    run["unadjusted"]=cells(original,a.tile/subdir/"cellbin.gef",a.tile/"native-unadjusted",xy,off,interior,totals)
    run["unadjusted_minus_foreground_umi"]=run["unadjusted"]["umi"]-run["independent_mask_foreground"]["umi"]
    if run["direct_adjust_exit"]==0:
        source,=list((a.tile/"direct-corrected").glob("*.adjusted.cellbin.gef"))
        run["adjusted"]=cells(source,a.tile/subdir/"adjusted.cellbin.gef",a.tile/"native-adjusted",xy,off,interior,totals)
    else:
        run["direct_diagnostic_n_jobs_zero"]="n_jobs == 0" in (a.tile/"direct-adjust.log").read_text()
        run["packaged_diagnostic_n_jobs_zero"]="n_jobs == 0" in (a.tile/"packaged-adjusted/runtime-error.txt").read_text()
    checked=[run["unadjusted"]]+([run["adjusted"]] if "adjusted" in run else [])
    run["status"]="PASS" if (all(c["all_dataset_values_exact"] and c["native_summary"]["passed"] for c in checked)
                             and run["unadjusted_minus_foreground_umi"]==0) else "DIFFERENCE"
    return run


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for opt in ("tile","mask","h5ad","out"):
        ap.add_argument("--"+opt,type=Path,required=True)
    a=ap.parse_args()
    a.out.write_text(json.dumps(evaluate(a),indent=2)+"\n")
