"""Generate direct MAGIC 3.0.0 numerical oracles on two public expression matrices."""
import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import warnings

import graphtools
import magic
import numpy as np
import pandas as pd


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_case(base, name, expression, params, genes=None, source=None):
    target = base / name
    target.mkdir()
    expr = expression.copy()
    expr.index.name = "cell"
    expr.to_csv(target/"expression.tsv", sep="\t", float_format="%.17g")
    # The exact round-trip reader avoids parser-induced changes at neighbor ties.
    expr = pd.read_csv(target/"expression.tsv", sep="\t", index_col="cell", float_precision="round_trip")
    if genes is not None:
        (target/"genes.txt").write_text("".join(g+"\n" for g in genes))
    seed = params.pop("seed", 37)
    opts = dict(random_state=seed, verbose=0, **params)
    accelerated = graphtools.graphs.NUMBA_AVAILABLE
    if name == "pbmc-float64":
        graphtools.graphs.NUMBA_AVAILABLE = False
    try:
        with warnings.catch_warnings(record=True) as observed:
            warnings.simplefilter("always")
            model = magic.MAGIC(**opts)
            required = "all_genes" if genes is None else genes
            if source is None:
                output = model.fit_transform(expr, genes=required)
            else:
                model.fit(source)
                output = model.transform(expr, genes=required)
            graph = model.graph
            K, P = graph.K.tocsr(), graph.diff_op.tocsr()
        K.eliminate_zeros()
        P.eliminate_zeros()
        assert not (K-K.T).nnz and np.allclose(np.asarray(P.sum(axis=1)).ravel(),1)
        rr, cc = K.nonzero()
        gt = pd.DataFrame(dict(cell=expr.index[rr],neighbor=expr.index[cc],affinity=np.asarray(K[rr,cc]).ravel(),
                               transition=np.asarray(P[rr,cc]).ravel()))
        gt.to_csv(target/"graph.tsv",sep="\t",index=False,float_format="%.17g")
        expected = pd.DataFrame(output, index=expr.index)
        expected.to_csv(target/"imputed.tsv",sep="\t",float_format="%.17g")
        if source is not None:
            source = pd.DataFrame(source, index=expr.index)
            source.columns = ["PC"+str(i+1) for i in range(source.shape[1])]
            source.iloc[::-1].to_csv(target/"coordinates.tsv",sep="\t",float_format="%.17g")
        pyparams = {}
        for name_in, name_out in (("knn","knn"),("knn_max","knn-max"),("n_pca","n-pca"),
                                  ("t","t"),("solver","solver"),("decay","decay")):
            if name_in in params:
                value = params[name_in]
                pyparams[name_out] = "none" if value is None else str(value)
        if source is not None:
            pyparams.pop("n-pca", None)
        if name == "pbmc-float64":
            pyparams["bandwidth-precision"] = "float64"
        pyparams["seed"] = str(seed)
        return dict(flags=pyparams,cells=len(expr),input_genes=expr.shape[1],genes=expected.shape[1],edges=K.nnz,
                    external_coordinates=source is not None,gene_selection=genes is not None,
                    independent_sparse_operator_max_abs=independent(expected,expr,P,params) if
                    params.get('solver','exact')=='exact' or (genes is not None and len(genes)<graph.data_nu.shape[1]) else None,
                    negative_outputs=int((expected.to_numpy()<0).sum()),source_warnings=sorted({str(w.message) for w in observed}),
                    output_sha256=sha(target/"imputed.tsv"),graph_sha256=sha(target/"graph.tsv"))
    finally:
        graphtools.graphs.NUMBA_AVAILABLE = accelerated


def independent(expected, expression, operator, params):
    y=expression.loc[:, expected.columns].to_numpy(copy=True)
    for _ in range(params.get("t",3)):
        y=operator @ y
    err=float(np.max(np.abs(y-expected.to_numpy())))
    assert err<1e-11
    return err


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("pbmc", "release-example", "out"):
        parser.add_argument("--"+arg,type=Path,required=True)
    args=parser.parse_args()
    args.out.mkdir()
    pb=pd.read_csv(args.pbmc,sep="\t",index_col="cell",float_precision="round_trip")
    example=pd.read_csv(args.release_example,float_precision="round_trip")
    example.index=["example-"+str(i) for i in range(len(example))]
    assert pb.shape==(80,230) and example.shape==(500,197)
    assert sha(args.release_example)=="a661a99ca42be8f0b1b55b2ec4e221f091244c4697cb5c2f69131fdbac5d2a1b"
    enc=pd.DataFrame(np.column_stack([np.sqrt(np.arange(1,81)),np.sin(np.arange(80)*1.273)]), index=pb.index)
    edge_ids=pd.Index(["edge-"+str(i) for i in range(8)],name="cell")
    signal=pd.DataFrame({"X":[4.,8.,-3.,2.,0.,1.,9.,5.],"Y":range(8),"Z":np.zeros(8)},index=edge_ids)
    tied=pd.DataFrame({"x":[0.,0.,0.,0.,1.,2.,3.,4.]},index=edge_ids)
    spaced=pd.DataFrame({"x":[0.,1.,4.,10.,11.,12.5,40.,100.]},index=edge_ids)
    cases={}
    designs=[
        ("edge-ties",signal,dict(knn=1,decay=None,t=2,n_pca=None),None,tied),
        ("edge-threshold",signal,dict(knn=1,knn_max=6,decay=2,t=1,n_pca=None),None,spaced),
        ("pbmc-default",pb,{}),
        ("pbmc-pca",pb,dict(n_pca=12,knn=7,knn_max=24,decay=2,t=5)),
        ("pbmc-approx",pb,dict(n_pca=12,knn=7,knn_max=24,decay=2,t=5,solver="approximate")),
        ("pbmc-short",pb,dict(n_pca=12,solver="approximate"),list(pb.columns[[12,0,3]])+["ABSENT-FEATURE"]),
        ("pbmc-binary",pb,dict(n_pca=None,knn=4,decay=None,t=1)),
        ("pbmc-float64",pb,dict(n_pca=None,knn=5,decay=4,t=2)),
        ("pbmc-keyed",pb,dict(n_pca=None,knn=4,knn_max=15,t=4),list(pb.columns[[5,1]]),enc),
        ("example-default",example,{}),
        ("example-large-cap",example,dict(n_pca=8,knn=3,knn_max=180,decay=1.7,t=2)),
    ]
    for name,expr,params,*extra in designs:
        cases[name]=read_case(args.out,name,expr,params,*extra)
    versions={k:importlib.metadata.version(k) for k in ("magic-impute","graphtools","numpy","pandas","scipy","scikit-learn","numba")}
    report=dict(status="PASS",versions=versions,numba_available=graphtools.graphs.NUMBA_AVAILABLE,
                source_sha256=dict(pbmc=sha(args.pbmc),release_example=sha(args.release_example)),cases=cases)
    (args.out/"direct.json").write_text(json.dumps(report,allow_nan=False,sort_keys=True,indent=2)+"\n")


if __name__=="__main__":
    main()
