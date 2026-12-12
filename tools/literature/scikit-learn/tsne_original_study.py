"""Recalculate original scikit-learn embeddings on the published P003 HFFc6 structural features."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import sys
import warnings

if not __debug__:
    raise SystemExit("Run the verifier without Python optimization so all comparisons execute.")

for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[name]="1"

import numpy as np
import scipy
import sklearn
from sklearn.manifold import TSNE
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_matrix(matrix):
    with matrix.open(encoding="utf8",newline="") as stream:
        reader=csv.reader(stream,delimiter="\t",quoting=csv.QUOTE_NONE)
        header=next(reader)
        assert header==["sample","RAD","LAF","TransAB","RG","SpD","ICP"]
        labels,values=[],[]
        for row in reader:
            assert len(row)==len(header)
            labels.append(row[0])
            values.append([float(v) for v in row[1:]])
    a=np.asarray(values,dtype=np.float64)
    assert a.shape==(15453,6) and len(set(labels))==len(labels) and np.isfinite(a).all()
    return labels,a


def original(matrix, destination, standardize):
    v=sklearn.__version__
    assert v in ("1.1.3","1.3.2","1.7.1")
    labels,x=read_matrix(matrix)
    destination.mkdir(mode=0o700)
    # P003 supplies these four options. The comparison uses the original release's defaults otherwise.
    opts=dict(perplexity=80.0,random_state=123,verbose=1,n_jobs=1)
    opts["max_iter" if v=="1.7.1" else "n_iter"]=300
    model=TSNE(**opts)
    with warnings.catch_warnings(record=True) as seen, threadpool_limits(limits=1):
        warnings.simplefilter("always")
        if standardize == "zscore":
            x = StandardScaler().fit_transform(x)
        assert np.max(abs(x.mean(axis=0))) < 1e-10 and np.max(abs(x.std(axis=0)-1)) < 1e-10
        coords=model.fit_transform(x)
    assert np.isfinite(coords).all()
    data=destination/"embedding.tsv"
    with data.open("w",encoding="utf8",newline="") as stream:
        rows=csv.writer(stream,delimiter="\t",lineterminator="\n")
        rows.writerow(["sample","TSNE1","TSNE2"])
        rows.writerows([label,float(xy[0]),float(xy[1])] for label,xy in zip(labels,coords))
    proof=dict(version=v,python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,
        samples=len(labels),features=x.shape[1],coordinates=int(coords.size),seed=123,perplexity=80,
        maximum_iterations=300,threads=1,standardization=standardize, states="published feature reconstruction",
        method=model.method,angle=model.angle,early_exaggeration=model.early_exaggeration,
        effective_init=model._init if v=="1.1.3" else model.init,
        learning_rate=float(model._learning_rate if v=="1.1.3" else model.learning_rate_),
        kl_divergence=float(model.kl_divergence_),n_iter=int(model.n_iter_),
        input_sha256=sha(matrix),embedding_sha256=sha(data),source_warnings=[str(w.message) for w in seen])
    (destination/"fit.json").write_text(json.dumps(proof,indent=2)+"\n",encoding="utf8")


def compare(matrix, original_dir, packaged, output):
    labels,x=read_matrix(matrix)
    ref=json.loads((original_dir/"fit.json").read_bytes())
    assert ref["input_sha256"] == sha(matrix)
    assert ref["embedding_sha256"] == sha(original_dir / "embedding.tsv")
    assert ref["samples"] == len(labels) and ref["features"] == x.shape[1]
    def coordinates(path):
        with path.open(encoding="utf8") as stream:
            rows=list(csv.DictReader(stream,delimiter="\t"))
        assert [r["sample"] for r in rows]==labels
        return np.array([[float(r["TSNE1"]),float(r["TSNE2"])] for r in rows])
    first=coordinates(original_dir/"embedding.tsv")
    second=coordinates(packaged/"embedding.tsv")
    assert first.shape == (len(labels), 2) and np.isfinite(first).all()
    assert np.array_equal(first, second)
    with (packaged/"fit.tsv").open() as stream:fit,=csv.DictReader(stream,delimiter="\t")
    assert (int(fit["n_samples"]), int(fit["n_features"])) == x.shape
    assert ref["kl_divergence"]==float(fit["kl_divergence"])
    assert ref["n_iter"]==int(fit["n_iter"]) and ref["learning_rate"]==float(fit["learning_rate"])
    runtime=json.loads((packaged/"runtime.json").read_bytes())
    assert runtime["sklearn"]==ref["version"] and runtime["effective_init"]==ref["effective_init"]
    assert runtime["standardization"] == ref["standardization"]
    assert runtime["numerical_threads"] == 1
    assert runtime["effective_learning_rate"] == ref["learning_rate"]
    for field in ("method", "seed", "angle", "perplexity", "early_exaggeration"):
        assert runtime[field] == ref[field]
    assert runtime["max_iterations"] == ref["maximum_iterations"]
    proof = dict(ref, status="PASS", sample_order_identical=True,
                 packaged_coordinate_difference=float(abs(first - second).max()),
                 packaged_output_sha256=sha(packaged / "embedding.tsv"),
                 kl_identical=True, stopping_index_identical=True, learning_rate_identical=True)
    output.write_text(json.dumps(proof,indent=2)+"\n",encoding="utf8")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode",choices=["direct","compare"])
    p.add_argument("matrix",type=Path)
    p.add_argument("original",type=Path)
    p.add_argument("--standardize",choices=["none","zscore"], default="none")
    p.add_argument("--packaged",type=Path)
    p.add_argument("--receipt",type=Path)
    args=p.parse_args()
    if args.mode=="direct":
        original(args.matrix,args.original,args.standardize)
    else:
        if args.packaged is None or args.receipt is None:
            p.error("compare requires --packaged and --receipt")
        compare(args.matrix,args.original,args.packaged,args.receipt)
