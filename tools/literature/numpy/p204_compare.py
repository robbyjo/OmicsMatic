"""Exercise the packaged P204 operation on the authors' public 100-by-300 simulated genotypes."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np

SOURCE = "cd3914184dbd729c19d4a0e10c536f8b6427cdb65e8910e036f6e58df1ba39ac"
TOL = 1e-12


def table(path):
    with path.open(encoding="utf8") as stream:
        return list(csv.reader(stream,delimiter="\t"))


def cli(jar, args, expected=0):
    p = subprocess.run(["java","-jar",str(jar),"numpy","gene-ld",*map(str,args),"--no-config","--no-log"],
                       capture_output=True,text=True)
    if p.returncode != expected:
        raise ValueError((args, expected, p.returncode, p.stderr[-1200:]))


def numeric(actual, expected):
    assert actual.shape == expected.shape and np.array_equal(np.isnan(actual), np.isnan(expected))
    finite = np.isfinite(expected)
    assert np.array_equal(finite,np.isfinite(actual))
    error = float(np.max(np.abs(actual[finite]-expected[finite]))) if np.any(finite) else 0.
    assert error <= TOL, (actual.shape,error,TOL)
    return error


def direct(x, mask, missing, identity):
    y = x[mask]
    freq = np.nanmean(x,axis=0)/2 if missing=="mean" else x.mean(axis=0)/2
    if missing=="mean":
        y = np.where(np.isnan(y),np.nanmean(y,axis=0),y)
    with np.errstate(invalid="ignore",divide="ignore"):
        r = np.corrcoef(y.T)
    # Retain the independent calculation's two triangles for comparison with the symmetric export.
    completed = np.zeros(x.shape[1],dtype=bool)
    for j in range(x.shape[1]):
        if identity and np.nanmin(x[:,j]) < np.nanmax(x[:,j]) and (np.all(y[:,j]==0) or np.all(y[:,j]==2)):
            completed[j] = True
    estimable = np.isfinite(np.diag(r)) | completed
    r[np.ix_(completed,estimable)] = 0
    r[np.ix_(estimable,completed)] = 0
    ii = np.flatnonzero(completed)
    r[ii,ii] = 1.
    return freq, np.minimum(freq,1-freq), r, completed


def compare(folder, names, x, mask, missing, identity):
    f = table(folder/"frequencies.tsv")
    corr = table(folder/"ld.tsv")
    assert [r[0] for r in f[1:]] == names == [r[0] for r in corr[1:]] == corr[0][1:]
    freq, maf, ref, completed = direct(x,mask,missing,identity)
    measured = np.array([r[1:] for r in corr[1:]],dtype=float)
    assert np.array_equal(measured,measured.T,equal_nan=True)
    assert [int(r[1]) for r in f[1:]] == np.sum(~np.isnan(x),axis=0).tolist()
    assert [int(r[4]) for r in f[1:]] == np.sum(~np.isnan(x[mask]),axis=0).tolist()
    assert [r[5]=="true" for r in f[1:]] == completed.tolist()
    return dict(frequency_max_abs=numeric(np.array([float(r[2]) for r in f[1:]]),freq),
                maf_max_abs=numeric(np.array([float(r[3]) for r in f[1:]]),maf),
                ld_max_abs=numeric(measured,ref), frequency_rows=len(names), signed_ld_cells=int(ref.size),
                finite_ld_cells=int(np.isfinite(ref).sum()), identity_completed=int(completed.sum()),
                undefined_diagonals=int(np.isnan(np.diag(ref)).sum()))


def run(source, jar, folder, author_reference):
    assert np.__version__ == "1.23.5"
    assert hashlib.sha256(source.read_bytes()).hexdigest() == SOURCE
    data = table(source)
    names = data[0]
    x = np.array(data[1:],dtype=float)
    n,m = x.shape
    assert (n,m)==(100,300)
    prefix = ["sample"+str(i+1) for i in range(n)]
    results = {}
    for case, sub, missing, identity in [("published-vignette",False,"propagate",False),
            ("subset-with-absence",True,"propagate",True),("missing-propagation",True,"propagate",False),
            ("subset-mean-imputation",True,"mean",True)]:
        matrix = x.copy()
        if case in {"missing-propagation","subset-mean-imputation"}:
            matrix[0:10,0:3] = np.nan
            matrix[1,6] = np.nan
        mask = np.arange(n) % 3 == 0 if sub else np.ones(n,dtype=bool)
        genotypes = folder/(case+".tsv.gz")
        with gzip.open(genotypes,"wt",encoding="utf8",newline="") as stream:
            writer = csv.writer(stream,delimiter="\t",lineterminator="\n")
            writer.writerow(["id",*names])
            writer.writerows([sid,*row] for sid,row in zip(prefix,matrix))
        args = ["--input",genotypes,"--missing",missing,"--absent-identity",str(identity).lower()]
        if sub:
            ids = folder/(case+"-subset.tsv")
            ids.write_text("id\n"+"\n".join(np.array(prefix)[mask][::-1])+"\n",encoding="utf8")
            args += ["--ld-samples",ids]
        for engine in ["java","numpy"]:
            out = folder/(case+"-"+engine)
            extra = ["--python",sys.executable] if engine=="numpy" else []
            cli(jar,[*args,*extra,"--out",out])
            summary = compare(out,names,matrix,mask,missing,identity)
            if case=="published-vignette":
                f = table(out/"frequencies.tsv")
                r = table(out/"ld.tsv")
                for name, digest, values in [
                    ("maf.f64le","b32cbee1c036db7fb5ea1cda593070394860d1ece84822651897ca64f9e6d1f3",
                     np.array([float(row[2]) for row in f[1:]])),
                    ("ld.row-major.f64le","9203746883cfe2d812c3f92cfb402e14974fd9964d74efb2815475f4398e2879",
                     np.array([row[1:] for row in r[1:]],dtype=float))]:
                    raw = (author_reference/name).read_bytes()
                    assert hashlib.sha256(raw).hexdigest() == digest
                    reference = np.frombuffer(raw,dtype="<f8").reshape(values.shape)
                    summary["original_r_"+name+"_max_abs"] = numeric(values,reference)
            results[case+"-"+engine] = summary
    for name, status, args in [
            ("missing-input",3,["--input",folder/"absent.tsv"]),
            ("missing-runtime",3,["--input",genotypes,"--python",str(folder/"absent-python")]),
            ("rejected-missing",2,["--input",genotypes,"--missing","error"]),
            ("upstream-rejected-missing",2,["--input",genotypes,"--missing","error","--python",sys.executable])]:
        out=folder/name
        cli(jar,[*args,"--out",out],status)
        assert (out/"WARNINGS.md").is_file() and not (out/"ld.tsv").exists() and not (out/"frequencies.tsv").exists()
    return dict(status="PASS", source_sha256=SOURCE, jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(),
        numpy=np.__version__, tolerance=TOL, source_kind="Authors' simulated package vignette", samples=n, variants=m,
        comparison=results, diagnostics=["missing-input SKIP3","missing-runtime SKIP3","native and upstream missing error FAIL2"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("jar",type=Path)
    parser.add_argument("author_reference",type=Path)
    parser.add_argument("output",type=Path)
    a = parser.parse_args()
    with TemporaryDirectory(dir=a.output.parent) as tmp:
        result = run(a.source,a.jar,Path(tmp),a.author_reference)
    a.output.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
