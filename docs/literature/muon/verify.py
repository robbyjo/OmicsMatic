"""Compare Java TF-IDF and LSI with the unmodified functions in muon 0.1.2."""
from __future__ import annotations

import argparse
import ast
import csv
import hashlib
import json
import logging
from pathlib import Path
import subprocess
import zipfile

import numpy as np
import scipy
from scipy.sparse import csr_matrix, dia_matrix, issparse
from scipy.sparse.linalg import svds

WHEEL = "61e0290b113f85177b7596e57aa01552c07700716fac3b8267506fc8a6881dba"


def sha(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


class AnnData:
    """Only the data containers accessed by the two ATAC functions."""
    def __init__(self, x):
        self.X = csr_matrix(x)
        self.shape = x.shape
        self.obsm, self.uns, self.varm = {}, {}, {}


def original(wheel, file, name):
    source = wheel.read("muon/_atac/" + file)
    tree = ast.parse(source)
    func, = [f for f in tree.body if isinstance(f, ast.FunctionDef) and f.name == name]
    scope = dict(globals())
    exec(compile(ast.Module([func], []), file, "exec"), scope)
    return scope[name]


def read(directory, name):
    with (directory / (name + ".tsv")).open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def compare(args, tfidf, lsi, shape, k, zeros=False):
    n, m = shape
    rng = np.random.default_rng(4517)
    x = rng.poisson(.37, size=shape).astype(float)
    if zeros:
        x[-1] = 0
        x[:, -1] = 0
    a = AnnData(x)
    with np.errstate(divide="ignore"):
        tfidf(a)
    lsi(a, n_comps=k)
    file = args.work / f"{n}-{m}.tsv"
    out = args.work / f"output-{n}-{m}"
    with file.open("w", encoding="utf8", newline="") as stream:
        stream.write("cell\tpeak\tcount\n")
        for i, row in enumerate(x):
            for j in np.flatnonzero(row) if i and row.any() else range(m):
                stream.write(f"c{i}\tp{j}\t{int(row[j])}\n")
    subprocess.run([args.java, "-jar", args.jar, "muon", "lsi", "--counts", file,
                    "--components", str(k), "--out", out, "--no-config", "--no-log"], check=True)
    assert [r["cell"] for r in read(out, "cells")] == [f"c{i}" for i in range(n)]
    assert [r["peak"] for r in read(out, "peaks")] == [f"p{j}" for j in range(m)]
    status = json.loads((out / "analysis-status.json").read_text())["status"]
    assert status == ("completed-with-warnings" if zeros else "completed")
    y = np.zeros(shape)
    rows = read(out, "tfidf")
    assert len(rows) == np.count_nonzero(x)
    for r in rows:
        y[int(r["cell"][1:]), int(r["peak"][1:])] = float(r["tfidf"])

    def axis(table, field, label, count):
        entries = read(out, table)
        assert len(entries) == count*k
        mat = np.full((count, k), np.nan)
        for r in entries:
            mat[int(r[label][1:]), int(r["component"])-1] = float(r[field])
        return mat

    u = axis("embeddings", "embedding", "cell", n)
    v = axis("loadings", "loading", "peak", m)
    sd = np.array([float(r["stdev"]) for r in read(out, "components")])
    signs = np.sign((v*a.varm["LSI"]).sum(axis=0))
    result = {"shape": shape, "components": k, "empty_axes": zeros, "input_sha256": sha(file)}
    for name, actual, expected in [
            ("tfidf", y, a.X.toarray()), ("embeddings", u*signs, a.obsm["X_lsi"]),
            ("loadings", v*signs, a.varm["LSI"]), ("stdev", sd, a.uns["lsi"]["stdev"])]:
        assert np.isfinite(actual).all() and actual.shape == expected.shape
        delta = float(np.max(np.abs(actual-expected)))
        assert delta < 1e-8, (shape, name, delta)
        result[name + "_max_abs_error"] = delta
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to keep comparison checks enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("java", "jar", "wheel", "work", "receipt"):
        parser.add_argument("--" + flag, type=Path, required=True)
    args = parser.parse_args()
    if sha(args.wheel) != WHEEL:
        raise ValueError("Use the exact muon 0.1.2 PyPI wheel")
    args.work.mkdir()
    with zipfile.ZipFile(args.wheel) as wheel:
        tfidf = original(wheel, "preproc.py", "tfidf")
        lsi = original(wheel, "tools.py", "lsi")
    cases = [compare(args, tfidf, lsi, dims, k, zeros) for dims, k, zeros in
             [((12, 17), 5, False), ((97, 64), 12, True), ((213, 503), 50, False)]]
    with args.receipt.open("x", encoding="utf8") as stream:
        json.dump(dict(jar_sha256=sha(args.jar), wheel_sha256=WHEEL, cases=cases,
                       numpy=np.__version__, scipy=scipy.__version__,
                       scope="Synthetic sparse ATAC function comparisons"), stream, indent=2)
        stream.write("\n")
