"""Reproduce R026 MOFA settings with seeded paired numeric data, then check the packaged CLI."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise SystemExit("Run without -O for comparison checks")
parser = argparse.ArgumentParser(description=__doc__)
for flag in ("jar","java","python","work","receipt"):
    parser.add_argument("--"+flag,required=True,type=lambda x: Path(x).resolve())
args = parser.parse_args()
if Path(sys.executable).resolve()!=args.python:
    raise SystemExit(subprocess.call([args.python,"-I","-B",__file__,*sys.argv[1:]]))
for name in ("OMP_NUM_THREADS","MKL_NUM_THREADS","OPENBLAS_NUM_THREADS"):
    os.environ[name] = "1"
import h5py
import numpy as np
from importlib.metadata import version
from mofapy2.run.entry_point import entry_point

assert version("mofapy2")=="0.7.5"
root = args.work
root.mkdir(parents=True)
assert not args.receipt.exists()


def sha(file):
    with file.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def read(file):
    with file.open(encoding="utf8",newline="") as f:
        return list(csv.reader(f,delimiter="\t"))


def call(name,op,*options,expected=0):
    out = root/name
    run = subprocess.run([args.java,"-jar",args.jar,"mofa",op,*options,"--out",out,
                          "--no-config","--no-log"],cwd=root,capture_output=True,text=True,timeout=420)
    assert run.returncode==expected,(name,run.stderr)
    assert json.loads((out/"analysis-status.json").read_text())["exit_code"]==expected
    if expected:
        assert ("SKIP3" if expected==3 else "FAIL2") in run.stderr
        assert not list(out.glob("*.tsv")) and not (out/"model.hdf5").exists()
    return out


# Single MOFA group across conditions, distinct IDs, two missing assay replicates.
samples = [f"sample{i:02d}" for i in range(32)]
labels = ["C","CC_s","CC_l","CCC","H","HH","HC","HHC"]
views = ["TRAP","ATAC","H3K4me3","H3K27me3","H3K27ac","H3K4me1"]
meta = root/"metadata.tsv"
with meta.open("w",newline="") as f:
    w = csv.writer(f,delimiter="\t")
    w.writerow(["sample","condition","experiment"])
    for i,s in enumerate(samples):
        w.writerow([s,labels[i%8],"E"+str(i//8)])
rng = np.random.default_rng(83019)
z = rng.normal(size=(32,5)) * np.array([1.45,1.16,.81,.65,.4])
data = root/"data.tsv"
selected = []
with data.open("w",newline="") as f:
    w = csv.writer(f,delimiter="\t")
    w.writerow(["view","feature",*reversed(samples)])
    for i,view in enumerate(views):
        n = (3004,66,62,57,44,38)[i]
        matrix = 7 + rng.normal(size=(n,5)) @ z.T + rng.normal(scale=1.5,size=(n,32))
        if i==0:
            matrix[:,18] = np.nan
        if i==2:
            matrix[:,19] = np.nan
        for j,row in enumerate(matrix):
            w.writerow([view,"V"+str(j),*["NA" if np.isnan(x) else x for x in row[::-1]]])
        sd = np.nanstd(matrix,axis=1,ddof=1)
        order = np.argsort(-sd,kind="stable")
        selected.append((matrix[order],sd[order],["V"+str(j) for j in order]))
common = ["--samples",meta,"--input",data]
prepared = call("rank","prepare",*common)
fit = call("fit","fit",*common,"--top","58","--python",args.python)
assert "missing view/sample" in (fit/"WARNINGS.md").read_text()


def check_selection(folder,limit):
    header,*rows = read(folder/"selected.tsv")
    assert header==["view","feature","sd",*samples]
    n = 0
    for view,(matrix,sd,features) in zip(views,selected):
        k = min(limit,len(features))
        values = rows[n:n+k]
        assert [r[:2] for r in values]==[[view,x] for x in features[:k]]
        np.testing.assert_allclose([float(r[2]) for r in values],sd[:k],atol=1e-12,rtol=0)
        parsed = np.asarray([[float(x) if x!="NA" else np.nan for x in r[3:]] for r in values])
        np.testing.assert_array_equal(parsed,matrix[:k])
        n += k
    assert n==len(rows)
    return n


assert "Converged!" in (fit/"provider.log").read_text(encoding="utf8")
ranked = check_selection(prepared,3000)
fitted = check_selection(fit,58)

# Direct upstream call uses independent arrays in metadata order before writing any TSV.
ref = entry_point()
ref.set_data_options(scale_views=True,scale_groups=False,center_groups=True,use_float32=True)
ref.set_data_matrix([[m[:58].T.copy(order="F")] for m,_,_ in selected],
                    likelihoods=["gaussian"]*len(views),views_names=views,
                    groups_names=["group1"],samples_names=[samples],
                    features_names=[[f"{i+1}:{x}" for x in features[:58]]
                                    for i,(_,_,features) in enumerate(selected)])
ref.set_model_options(factors=5,spikeslab_weights=False,spikeslab_factors=False,
                      ard_factors=False,ard_weights=True)
ref.set_train_options(iter=1000,startELBO=1,freqELBO=5,dropR2=-1,
                      seed=42,weight_views=True,convergence_mode="slow")
ref.build()
ref.run()

# Use raw posterior expectations and R2. The saved HDF5 model ranks factors by summed R2.
per = ref.model.calculate_variance_explained()[0]
total = ref.model.calculate_variance_explained(total=True)[0]
order = np.argsort(per.sum(axis=0))[::-1]
expected = {
    "scores": ref.model.nodes["Z"].getExpectation()[:,order],
    "weights": np.vstack([w[:,order] for w in ref.model.nodes["W"].getExpectation()]),
    "variance": np.column_stack((per[:,order]*100,total*100))
}
keys = {
    "scores": read(meta)[1:],
    "weights": [r[:2] for r in read(fit/"selected.tsv")[1:]],
    "variance": [[v] for v in views]
}
errors = {}
with h5py.File(fit/"model.hdf5","r") as h:
    assert h["samples/group1"].asstr()[:].tolist()==samples
    assert h["views/views"].asstr()[:].tolist()==views
    assert np.isfinite(h["training_stats/elbo"][:]).any()
    for name,values in expected.items():
        width = len(keys[name][0])
        header,*rows = read(fit/(name+".tsv"))
        assert header[width:width+5]==["Factor"+str(i+1) for i in range(5)]
        assert [r[:width] for r in rows]==keys[name]
        numeric = np.asarray([r[width:] for r in rows],dtype=float)
        np.testing.assert_allclose(numeric,values,rtol=1e-6,atol=1e-6)
        errors[name] = float(np.max(np.abs(numeric-values)))
    np.testing.assert_allclose(h["expectations/Z/group1"][:].T,expected["scores"],rtol=1e-6,atol=1e-6)
    assert [len(h["features/"+v]) for v in views]==[min(58,len(m)) for m,_,_ in selected]
call("missing","fit",*common,"--python",root/"missing",expected=3)
wrong = root/"wrong.tsv"
wrong.write_bytes(data.read_bytes().replace(b"sample00",b"unknown",1))
call("mismatch","prepare","--samples",meta,"--input",wrong,expected=2)

result = dict(tool="mofa",jar_sha256=sha(args.jar),verifier_sha256=sha(Path(__file__)),
              study="R026",fixture="synthetic",seed=42,views=views,samples=len(samples),
              factors=5,features_default=ranked,features_fit=fitted,exits=[0,2,3],
              dimensions={k:list(v.shape) for k,v in expected.items()},max_absolute_error=errors,
              converged="Converged!" in (fit/"provider.log").read_text(encoding="utf8"),
              versions={n:version(n) for n in ["mofapy2","numpy","scipy","scikit-learn","pandas","h5py"]})
with args.receipt.open("x",encoding="utf8") as f:
    print(json.dumps(result,indent=2),file=f)
print(result)
