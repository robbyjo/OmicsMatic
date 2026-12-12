"""Compare genome-wide embeddings with exact neighbor ranks for a fixed random panel of index loci."""
import argparse
import csv
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def matrix(path):
    with path.open(encoding="utf8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        header = next(rows)
        ids, values = [], []
        for row in rows:
            ids.append(row[0])
            values.append([float(x) for x in row[1:]])
    values = np.asarray(values, dtype=np.float64)
    if len(set(ids)) != len(ids) or not np.isfinite(values).all():
        raise ValueError(f"Invalid or duplicate observations in {path}")
    return ids, header[1:], values


def neighbors(values, anchor_ids):
    # Self never enters a neighbor list. Tied distances use original source order.
    ranks = np.empty((len(anchor_ids),len(values)), dtype=np.int32)
    nearest = np.empty((len(anchor_ids),80), dtype=np.int32)
    indices = np.arange(len(values), dtype=np.int32)
    for start in range(0,len(anchor_ids),32):
        selected = anchor_ids[start:start + 32]
        dist = cdist(values[selected],values, metric="sqeuclidean")
        dist[np.arange(len(selected)),selected] = np.inf
        order = np.argsort(dist, axis=1, kind="stable")
        batch = ranks[start:start + len(selected)]
        np.put_along_axis(batch,order,np.broadcast_to(indices+1,order.shape),axis=1)
        nearest[start:start + len(selected)] = order[:,:80]
    return ranks, nearest


def rank_metrics(reference_ranks, embedding_nearest):
    n = reference_ranks.shape[1]
    results = {}
    for k in (10,30,80):
        reference = np.take_along_axis(reference_ranks,embedding_nearest[:,:k],axis=1)
        false_neighbors = np.maximum(reference-k,0).sum(axis=1)
        trust = 1 - 2 * false_neighbors / (k * (2*n - 3*k - 1))
        recall = (reference <= k).mean(axis=1)
        results[k] = dict(mean_neighbor_recall=float(recall.mean()),mean_trustworthiness=float(trust.mean()))
    return results


def shape_comparison(a,b,pairs):
    # Orthogonal Procrustes includes reflection, translation and one fitted scale factor.
    a, b = a-a.mean(axis=0), b-b.mean(axis=0)
    a, b = a/np.linalg.norm(a), b/np.linalg.norm(b)
    singular = np.linalg.svd(a.T @ b,compute_uv=False)
    similarity = min(1.0,float(singular.sum()))
    left, right = pairs.T
    da = np.linalg.norm(a[left]-a[right],axis=1)
    db = np.linalg.norm(b[left]-b[right],axis=1)
    return dict(procrustes_disparity=1-similarity**2,
                pair_distance_spearman=float(spearmanr(da,db).statistic))


def compare(args):
    ids,features,x = matrix(args.matrix)
    if features != ["RAD","LAF","TransAB","RG","SpD","ICP"] or len(ids) != (13896 if args.domain else 15453):
        raise ValueError("Use the HFFc6 six-feature matrix for the selected locus universe in source order")
    x = (x - x.mean(axis=0))/x.std(axis=0,ddof=0)
    rng = np.random.default_rng(123)
    anchors = np.sort(rng.choice(len(ids),size=512,replace=False))
    first = rng.integers(len(ids),size=50000)
    second = rng.integers(len(ids)-1,size=len(first))
    pairs = np.stack((first,second+(second>=first)),axis=1)
    original,_ = neighbors(x,anchors)
    ranks, nearest, embeddings, comparisons = {}, {}, {}, {}
    result = dict(loci=len(ids), features=features, matrix_sha256=digest(args.matrix),
                  anchor_count=len(anchors), anchor_rng="NumPy default_rng PCG64, seed 123",
                  anchor_index_sha256=hashlib.sha256(anchors.astype("<i4").tobytes()).hexdigest(),
                  distance_pairs=len(pairs), tie_order="source row", fits={}, pairwise=comparisons)
    for name,filename in args.embedding:
        if name in ranks:
            raise ValueError(f"Duplicate fit name {name}")
        path=Path(filename)
        fit_ids, axes, positions = matrix(path)
        if args.domain and len(fit_ids) == 15453:
            indices = {label:index for index,label in enumerate(fit_ids)}
            positions = positions[[indices[label] for label in ids]]
            fit_ids = ids
        if fit_ids != ids or len(axes) != 2:
            raise ValueError(f"Embedding labels or axes differ in {path}")
        embeddings[name] = positions
        ranks[name], nearest[name] = neighbors(positions,anchors)
        result["fits"][name] = dict(embedding_sha256=digest(path),
                                   input_geometry=rank_metrics(original,nearest[name]))
    for a,b in itertools.combinations(embeddings,2):
        comparisons[f"{a} vs {b}"] = dict(neighbor_overlap={k:v["mean_neighbor_recall"] for k,v in
                                          rank_metrics(ranks[a],nearest[b]).items()},
                                          **shape_comparison(embeddings[a],embeddings[b],pairs))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matrix",type=Path,required=True,help="Unscaled six-feature table")
    parser.add_argument("--domain",action="store_true",help="Compare full or domain-only fits on the same 13,896 domain loci")
    parser.add_argument("--embedding",nargs=2,action="append",required=True,metavar=("NAME","TSV"))
    parser.add_argument("--out",type=Path,required=True)
    options=parser.parse_args()
    serialized = json.dumps(compare(options),indent=2,allow_nan=False) + "\n"
    with options.out.open("x",encoding="utf8") as stream:
        stream.write(serialized)
