"""Run genuine SnapATAC2 2.4.0 operations directly against the released P043 mouse library."""
import argparse
import csv
import os
from importlib.metadata import version
from pathlib import Path

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "RAYON_NUM_THREADS", "POLARS_MAX_THREADS", "NUMBA_NUM_THREADS"):
    os.environ[variable] = "1"


def selected_insertions(snap, source, barcodes, output):
    selected = set(barcodes.read_text().splitlines()[1:])
    base = snap.read(source, backed="r")
    try:
        idx = [i for i, b in enumerate(base.obs_names) if b in selected]
        if len(idx) != len(selected) or len(idx) != 1024:
            raise ValueError("P043 benchmark requires the same 1,024 retained cells")
        return base.subset(obs_indices=idx, out=output)
    finally:
        base.close()


def run(op, originals, prepared, out):
    import snapatac2 as snap
    import numpy as np
    from sklearn.metrics import silhouette_score

    if version("snapatac2") != "2.4.0":
        raise ValueError("The P043 comparison requires SnapATAC2 2.4.0")
    source = prepared / "P043.h5ad"
    if op == "gene-activity":
        data = snap.read(source, backed="r")
        try:
            genes = snap.pp.make_gene_matrix(data, gene_anno=originals/"gencode.vM25.basic.annotation.gff3.gz",
                                             file=out/"activity.h5ad", use_x=False, id_type="gene")
            genes.close()
        finally:
            data.close()
        return
    if op == "subset":
        selected_insertions(snap,source,prepared/"P043-barcodes.tsv",out/"subset.h5ad").close()
        return
    data = selected_insertions(snap, source, prepared/"P043-barcodes.tsv", out/(op+".h5ad"))
    try:
        if op == "doublets":
            exclude = ["chrM", "M", "chrUn*"]
        else:
            chrom = {f"chr{i}" for i in range(1,20)} | {"chrX","chrY"}
            exclude = [s for s in data.uns["reference_sequences"]["reference_seq_name"] if s not in chrom]
        snap.pp.add_tile_matrix(data, bin_size=500, exclude_chroms=exclude, n_jobs=1)
        snap.pp.select_features(data,n_features=99_999_999,filter_lower_quantile=.005,filter_upper_quantile=.005,
                                blacklist=originals/"mm10.blacklist.bed",max_iter=1,n_jobs=1)
        if op == "doublets":
            snap.pp.scrublet(data,features="selected",expected_doublet_rate=.08,random_state=0,n_jobs=1)
        else:
            snap.tl.spectral(data,n_comps=50,features="selected",random_state=0,sample_size=None,
                             distance_metric="cosine",weighted_by_sd=True)
            snap.pp.knn(data,n_neighbors=50,use_rep="X_spectral",method="exact",n_jobs=1,random_state=0)
            with (out/"silhouette.tsv").open("w") as f:
                writer=csv.writer(f,delimiter="\t",lineterminator="\n")
                writer.writerow(["resolution","silhouette"])
                for resolution in [.2,.8]:
                    key="leiden_"+str(resolution)
                    snap.tl.leiden(data,resolution=resolution,objective_function="modularity",weighted=True,
                                   min_cluster_size=50,n_iterations=-1,random_state=0,key_added=key)
                    labels=np.array(data.obs[key].to_list(),dtype=str)
                    m=labels!="-1"
                    k=len(set(labels[m]))
                    value=silhouette_score(data.obsm["X_spectral"][m],labels[m]) if 1<k<int(m.sum()) else "NA"
                    writer.writerow([resolution,value])
    finally:
        data.close()


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation",choices=["gene-activity","cluster","doublets","subset"])
    p.add_argument("originals",type=Path)
    p.add_argument("prepared",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    a.output.mkdir()
    run(a.operation,a.originals,a.prepared,a.output)
