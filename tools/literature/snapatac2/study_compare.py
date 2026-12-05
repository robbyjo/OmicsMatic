"""Check the paired original and packaged SnapATAC2 runs using private, ordered assay outputs."""
import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.spatial.distance import pdist
from scipy.stats import spearmanr
from itertools import combinations
from sklearn.metrics import adjusted_rand_score


def axis(group):
    return group[group.attrs["_index"]]


def assert_axes(left, right):
    for key in ("obs", "var"):
        a, b = axis(left[key]), axis(right[key])
        if a.shape != b.shape:
            raise ValueError("Matrix dimensions differ")
        for i in range(0, len(a), 50000):
            if not np.array_equal(a[i:i+50000],b[i:i+50000]):
                raise ValueError("Matrix identifiers or order differ")


def sparse(group):
    result=csr_matrix((group["data"][:],group["indices"][:],group["indptr"][:]),shape=tuple(group.attrs["shape"]))
    result.sum_duplicates()
    result.sort_indices()
    return result


def same_counts(left, right):
    if left.shape != right.shape or (left!=right).nnz:
        raise ValueError("Count entries differ")
    return {"cells":left.shape[0],"features":left.shape[1],"nonzero_entries":left.nnz}


def absmax(values):
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite values in the comparison")
    return float(np.max(np.abs(values),initial=0))


def labels(obs, key):
    data=obs[key]
    if isinstance(data,h5py.Group):
        if np.any(data["codes"][:]<0):
            raise ValueError("Missing stored clustering assignment")
        return data["categories"].asstr()[:][data["codes"][:]]
    return data.asstr()[:]


def study(root,prefix,jar):
    source=root/"prepared/P043.h5ad"
    with h5py.File(root/"direct-gene-activity/activity.h5ad") as d, h5py.File(root/(prefix+"-gene")/"results/activity.h5ad") as p:
        assert_axes(d,p)
        gene=same_counts(sparse(d["X"]),sparse(p["X"]))
    with h5py.File(root/"direct-cluster/cluster.h5ad") as d, h5py.File(root/(prefix+"-cluster")/"results/cluster.h5ad") as p:
        assert_axes(d,p)
        tiles=sparse(d["X"])
        cluster={"tiles":same_counts(tiles,sparse(p["X"]))}
        bar=axis(d["obs"]).asstr()[:]
        with h5py.File(source) as s:
            source_ix={b:i for i,b in enumerate(axis(s["obs"]).asstr()[:])}
            published=sparse(s["X"])[[source_ix[b] for b in bar]]
            cluster["against_original_deposit_tiles"]=same_counts(tiles,published)
        if not np.array_equal(d["var/selected"][:],p["var/selected"][:]):
            raise ValueError("Selected tiles differ")
        coords1=d["obsm/X_spectral"][:]
        coords2=p["obsm/X_spectral"][:]
        eig1=pdist(coords1)
        eig2=pdist(coords2)
        distance_difference=absmax(eig1-eig2)
        if not np.allclose(eig1,eig2,atol=1e-7,rtol=1e-6):
            raise ValueError("Spectral pair distances differ")
        g1=sparse(d["obsp/distances"])
        g2=sparse(p["obsp/distances"])
        if not np.array_equal(g1.indptr,g2.indptr) or not np.array_equal(g1.indices,g2.indices):
            raise ValueError("Exact neighbor assignments differ")
        graph_distance_difference=absmax(g1.data-g2.data)
        if not np.allclose(g1.data,g2.data,atol=1e-7,rtol=1e-6):
            raise ValueError("Neighbor distances differ")
        cluster.update(selected_tiles=int(d["var/selected"][:].sum()),spectral_components=coords1.shape[1],
                       pairwise_embedding_distances=len(eig1),maximum_pairwise_distance_difference=distance_difference,
                       common_neighbor_edges=g1.nnz,maximum_neighbor_distance_difference=graph_distance_difference)
        atlas=pd.read_csv(root/"prepared/P043-atlas-labels.tsv",sep="\t",dtype=str).set_index("barcode").loc[bar]
        ref_scores=pd.read_csv(root/"direct-cluster/silhouette.tsv",sep="\t").set_index("resolution")
        package_scores=pd.read_csv(root/(prefix+"-cluster")/"results/resolutions.tsv",sep="\t").set_index("resolution")
        comparisons=[]
        for resolution in [.2,.8]:
            key="leiden_"+str(resolution)
            x,y=labels(d["obs"],key),labels(p["obs"],key)
            ari=float(adjusted_rand_score(x,y))
            if ari!=1:
                raise ValueError("Original and packaged partitions differ")
            diff=abs(float(ref_scores.loc[resolution,"silhouette"])-float(package_scores.loc[resolution,"silhouette"]))
            if not np.isfinite(diff) or diff>1e-7:
                raise ValueError("Original and packaged silhouette values differ")
            m=x!="-1"
            comparisons.append({"resolution":resolution,"assigned_cells":int(m.sum()),"unassigned_cells":int((~m).sum()),
                                "original_packaged_label_matches":int(np.sum(x==y)),"partition_adjusted_rand":ari,
                                "silhouette_absolute_difference":diff,
                                "assigned_subset_vs_published_full_atlas_L1_adjusted_rand":float(adjusted_rand_score(atlas.loc[m,"L1"],x[m])),
                                "retained_clusters_in_subset":len(set(x[m]))})
        cluster["resolutions"]=comparisons
    with h5py.File(root/"direct-doublets/doublets.h5ad") as d, h5py.File(root/(prefix+"-doublets")/"results/doublets.h5ad") as p:
        assert_axes(d,p)
        result={}
        source_paths=[root/"direct-doublets-rep2/doublets.h5ad",root/"direct-doublets-rep3/doublets.h5ad"]
        for key in ["obs/doublet_probability","obs/doublet_score","uns/scrublet_sim_doublet_score"]:
            a,b=d[key][:],p[key][:]
            repeats=[a]
            for path in source_paths:
                with h5py.File(path) as extra:
                    repeats.append(extra[key][:])
            paired=[absmax(x-y) for x,y in combinations(repeats,2)]
            delta=absmax(a-b)
            result[key.split("/")[-1]]={"compared":len(a),"maximum_absolute_difference":delta,
                "exact_element_matches":int(np.sum(a==b)),"strict_allclose_rtol_1e_7_atol_1e_9":bool(np.allclose(a,b,rtol=1e-7,atol=1e-9)),
                "spearman_rank_correlation":float(spearmanr(a,b)[0]),"three_original_pairwise_maximum_errors":paired,
                "difference_exceeds_largest_original_repeat_difference":bool(delta>max(paired))}
        calls=d["obs/doublet_probability"][:]>0.5
        package_calls=p["obs/doublet_probability"][:]>0.5
        repeat_calls=[calls]
        for path in source_paths:
            with h5py.File(path) as h:
                repeat_calls.append(h["obs/doublet_probability"][:]>0.5)
        result["direct_positive_calls_in_three_repeats"]=[int(c.sum()) for c in repeat_calls]
        result["packaged_positive_calls_among_originally_retained_cells"]=int(package_calls.sum())
        result["direct_vs_packaged_call_disagreements"]=int((calls!=package_calls).sum())
        result["source_repeat_pairwise_call_disagreements"]=[int((x!=y).sum()) for x,y in combinations(repeat_calls,2)]
        result["strict_all_vectors_pass"]=all(row["strict_allclose_rtol_1e_7_atol_1e_9"] for row in result.values() if isinstance(row,dict))
        result["scope"]="Repeat differences describe the three observed original runs. The source H5AD contains cells that previously passed doublet removal."
    with jar.open("rb") as f:
        h=hashlib.sha256()
        for block in iter(lambda:f.read(4*2**20),b""):
            h.update(block)
        digest=h.hexdigest()
    return {"qualified_jar_sha256":digest,"original_snapatac2_version":"2.4.0","p043_gene_activity":gene,
            "p043_within_sample_clustering":cluster,"p043_postfilter_doublets":result,
            "cluster_warnings":json.loads((root/(prefix+"-cluster")/"results/run.json").read_text())["warnings"],
            "p043_source":json.loads((root/"P043.json").read_text()),"p099_source":json.loads((root/"P099.json").read_text())}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root",type=Path)
    parser.add_argument("packaged_prefix")
    parser.add_argument("jar",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--earlier-comparison",type=Path)
    a=parser.parse_args()
    r=study(a.root,a.packaged_prefix,a.jar)
    if a.earlier_comparison is not None:
        earlier=json.loads(a.earlier_comparison.read_text())
        r["earlier_jar_doublet_check"]={"jar_sha256":earlier["qualified_jar_sha256"],
                                       "diagnostics":earlier["p043_postfilter_doublets"]}
    a.output.write_text(json.dumps(r,indent=2,allow_nan=False)+"\n")
