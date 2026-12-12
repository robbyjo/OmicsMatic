"""Compare the version-checked t-SNE entry point with direct scikit-learn estimator calls."""
import argparse
import contextlib
import csv
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import warnings

if not __debug__:
    raise SystemExit("Run the verifier without Python optimization so all comparisons execute.")

for variable in ["OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"]:
    os.environ[variable] = "1"

import numpy as np
import sklearn
from sklearn.manifold import TSNE, trustworthiness
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

VERSIONS = ("1.1.3","1.3.2","1.7.1")


def source_inputs(directory):
    # Differently scaled features exercise the published preprocessing step.
    i = np.arange(168,dtype=float)
    cl = (i.astype(int) % 7)
    inputs = np.column_stack([4.0*cl+np.sin(i/5), cl%3+np.cos(i/7), np.sin(i/11)+.05*cl,
                              100*np.cos((i+cl)/3), i/300+np.sin(i/19), (i % 11)*.3+cl])
    labels = [f"region-{j:05d}" for j in range(len(i))]
    labels[:4] = ["001","NA","0003",'label"quoted']
    matrix = directory/"matrix.tsv.gz"
    with gzip.open(matrix,"wt",encoding="utf8",newline="") as stream:
        out=csv.writer(stream,delimiter="\t",lineterminator="\n",quoting=csv.QUOTE_NONE,quotechar=None)
        out.writerow(["sample","sample","LAF","TransAB","RG","SpD","ICP"])
        out.writerows([label,*values] for label,values in zip(labels,inputs))
    return matrix,labels,inputs


def direct(x, opts, version):
    x=StandardScaler().fit_transform(x) if opts["standardize"]=="zscore" else x
    params=dict(n_components=2,metric="euclidean",n_jobs=1,perplexity=opts["perplexity"],
                method=opts["method"],early_exaggeration=opts["early-exaggeration"],
                random_state=opts["seed"],angle=opts["angle"],verbose=opts["verbose"])
    params["max_iter" if version=="1.7.1" else "n_iter"]=opts["iterations"]
    if opts["init"]!="default":
        params["init"]=opts["init"]
    if opts["learning-rate"]!="default":
        params["learning_rate"]=opts["learning-rate"]
    with warnings.catch_warnings(record=True) as w, contextlib.redirect_stdout(io.StringIO()), threadpool_limits(limits=1):
        warnings.simplefilter("always")
        estimator=TSNE(**params)
        xy=estimator.fit_transform(x)
        trust=float(trustworthiness(x,xy,n_neighbors=10))
    init=estimator._init if version=="1.1.3" else estimator.init
    rate=float(estimator._learning_rate if version=="1.1.3" else estimator.learning_rate_)
    return xy,float(estimator.kl_divergence_),int(estimator.n_iter_),init,rate,trust,[a.category.__name__ for a in w]


def start(executable, path, matrix, version, opts, out, expected=0, python=None):
    options = [s for k,v in opts.items() for s in ("--"+k,str(v))]
    if executable=="jar":
        cmd=["java","-jar",str(path),"sklearn","tsne","--matrix",str(matrix),"--reference-version",version,"--python",python or sys.executable,
             *options,"--out",str(out),"--no-config","--no-log"]
    else:
        out.mkdir()
        cmd=[python or sys.executable,"-B",str(path),str(matrix),version,*options]
    proc=subprocess.run(cmd,cwd=out.parent if executable=="jar" else out,capture_output=True,text=True,timeout=180)
    assert proc.returncode==expected,(out.name,proc.returncode,expected,proc.stdout[-700:],proc.stderr[-900:])
    if expected:
        assert not (out/"embedding.tsv").exists() and not (out/"fit.tsv").exists()
        note=out/("WARNINGS.md" if executable=="jar" else "problem.txt")
        assert note.is_file() and note.read_text().strip()
        return note.read_text().strip()
    return None


def load(path):
    with path.open(encoding="utf8") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def check(executable,path,work):
    version=sklearn.__version__
    assert version in VERSIONS
    matrix,labels,x=source_inputs(work)
    common=dict(method="barnes_hut",perplexity=80,iterations=300,seed=123,init="default",
                angle=.5,standardize="zscore",verbose=1)
    common.update({"learning-rate":"default","early-exaggeration":12.0})
    cases={"paper-parameters":common,
           "exact-pca":dict(common,method="exact",perplexity=19,init="pca",standardize="none",**{"learning-rate":"auto"}),
           "exact-random":dict(common,method="exact",perplexity=12,init="random",iterations=360,seed=932,
                               **{"early-exaggeration":8,"learning-rate":172.5}),
           "barnes-hut-angle-zero":dict(common,perplexity=23,angle=0.0,init="random",seed=41,standardize="none",**{"learning-rate":50.}),
           "iteration-boundary":dict(common,method="exact",iterations=250,perplexity=22,init="random",verbose=0)}
    results={}
    for name,opts in cases.items():
        dest=work/name
        start(executable,path,matrix,version,opts,dest)
        emb=load(dest/"embedding.tsv")
        fit,=load(dest/"fit.tsv")
        runtime=json.loads((dest/"runtime.json").read_text())
        ref,kl,idx,init,rate,trust,source_warnings=direct(x,opts,version)
        actual=np.array([[r["TSNE1"],r["TSNE2"]] for r in emb],dtype=float)
        assert [r["sample"] for r in emb]==labels
        assert np.array_equal(actual,ref), (name,float(np.max(np.abs(actual-ref))))
        assert (float(fit["kl_divergence"]),int(fit["n_iter"]),float(fit["learning_rate"]))==(kl,idx,rate)
        assert (int(fit["n_samples"]),int(fit["n_features"]))==x.shape
        assert runtime["effective_init"]==init and runtime["effective_learning_rate"]==rate
        assert runtime["sklearn"]==version and runtime["numerical_threads"]==1
        warning_file=dest/("WARNINGS.md" if executable=="jar" else "warnings.txt")
        text=warning_file.read_text() if warning_file.is_file() else ""
        assert all(category in text for category in source_warnings)
        if name=="iteration-boundary":
            assert "250" in text and "exaggeration" in text and kl==np.finfo(float).max
        results[name]=dict(samples=len(ref),coordinates=ref.size,embedding_dtype=str(ref.dtype),
            original_kl=kl,original_n_iter=idx,effective_init=init,effective_learning_rate=rate,
            max_embedding_abs_difference=float(np.max(np.abs(actual-ref))),fit_fields_exact=True,
            trustworthiness_k10=trust,source_warning_classes=source_warnings)
    dest=work/"repeat"
    start(executable,path,matrix,version,common,dest)
    for file in ["embedding.tsv","fit.tsv"]:
        assert (dest/file).read_bytes()==(work/"paper-parameters"/file).read_bytes()
    failed={}
    for name,changes in {"perplexity-at-n":{"perplexity":len(x)},"too-few-iterations":{"iterations":249},
                         "negative-rate":{"learning-rate":-4.}}.items():
        start(executable,path,matrix,version,dict(common,**changes),work/name,2)
        failed[name]=2
    wrong=next(v for v in VERSIONS if v!=version)
    start(executable,path,matrix,wrong,common,work/"release-mismatch",3)
    failed["release-mismatch"]=3
    if executable=="jar":
        start(executable,path,matrix,version,common,work/"runtime-missing",3,python=str(work/"missing-python"))
        start(executable,path,work/"absent.tsv",version,common,work/"matrix-missing",3)
        failed.update({"runtime-missing":3,"matrix-missing":3})
    return dict(status="PASS",version=version,execution=executable,artifact_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        sample_order_and_literal_labels_preserved=True,repeat_coordinates_and_fit_byte_identical=True,
        cases=results,diagnostics=failed)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("execution",choices=["worker","jar"])
    parser.add_argument("artifact",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(dir=args.output.parent) as folder:
        data=check(args.execution,args.artifact.resolve(),Path(folder))
    args.output.write_text(json.dumps(data,indent=2)+"\n",encoding="utf8")
