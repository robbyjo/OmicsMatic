"""Verify the neighborhood operations with R008 Figure 4d and the two cited notebooks."""
import argparse
import ast
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
import pandas as pd
import scipy.stats as st
import sklearn
import statsmodels.api as sm
from sklearn.cluster import MiniBatchKMeans
from sklearn.neighbors import NearestNeighbors
from threadpoolctl import threadpool_limits

SHA = {
    "fig4.xlsx": "1494251604bf92e301526011d42b409afe4816d8d05bc72b2bb03c6d819d2a24",
    "identify.ipynb": "0c9460603c1f8deedb027908f618b7c144e285260e26cc7def85862cced5cfff",
    "ols.ipynb": "bc0df4b1137e7379872e55d7ae0a42fd1d8e9eb3e2cb76b8feae18c0d3b8aa15",
}


def sha(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def function(path, name, params):
    nb = json.loads(path.read_text(encoding="utf8"))
    src = "\n".join("".join(c["source"]) for c in nb["cells"] if c["cell_type"] == "code")
    f, = [node for node in ast.parse(src).body if isinstance(node, ast.FunctionDef) and node.name == name]
    scope = dict(globals(), **params)
    exec(compile(ast.Module([f], []), str(path), "exec"), scope)
    return scope[name]


def write(args, file, table):
    f = args.work / (file+".tsv")
    table.to_csv(f, sep="\t", index=False)
    return f


def run(args, name, cmd, *tail):
    out = args.work / name
    subprocess.run([args.java, "-jar", args.jar, "cell-neighborhood", cmd, *tail,
                    "--out", out, "--no-config", "--no-log"], check=True)
    return out


def study(args):
    data = pd.read_excel(args.source / "fig4.xlsx", sheet_name="source_data_Figure_4d")
    assert data.shape == (320, 7) and data.Image.nunique() == 32
    g = data[["Image", "progressed"]].drop_duplicates()
    assert len(g) == 32 and (g.progressed == "No").sum() == 13 and (g.progressed == "Yes").sum() == 19
    groups = write(args, "groups", pd.DataFrame(dict(image=g.Image, group=(g.progressed == "Yes").astype(int))))
    freq = write(args, "input", pd.DataFrame(dict(image=data.Image, neighborhood=data.neighbourhood,
                                                 frequency=data.frequency)))
    stats = {}
    for mode in ("welch", "pooled"):
        out = run(args, mode, "compare", "--groups", groups, "--frequencies", freq, "--variance", mode)
        table = pd.read_csv(out / "comparisons.tsv", sep="\t").set_index("neighborhood")
        assert len(table) == 10 and (table.status == "ok").all()
        diff, archive = [], []
        for k, subset in data.groupby("neighbourhood"):
            assert subset.p_value.nunique() == 1
            a, b = (subset[subset.progressed == label].frequency for label in ["No", "Yes"])
            p = table.loc[k, "pvalue"]
            diff.append(abs(p-st.ttest_ind(a, b, equal_var=(mode == "pooled")).pvalue))
            archive.append(abs(p-subset.p_value.iloc[0]))
        assert max(diff) < 1e-10
        stats[mode] = dict(max_scipy_error=max(diff), max_published_error=max(archive),
                           matches_within_1e_7=sum(int(x < 1e-7) for x in archive))
    assert stats["welch"]["matches_within_1e_7"] == 10
    return stats


def delta(a, b, limit=1e-9):
    assert a.shape == b.shape
    err = float(np.max(np.abs(a-b)))
    assert err < limit, err
    return err


def synthetic(args):
    rng = np.random.default_rng(72)
    n = 1200
    image = np.tile(["field"+str(i) for i in range(20)], n//20)
    xy = rng.uniform(0, 100, size=(n, 2))
    obs = pd.DataFrame(dict(image=image, cell=np.arange(n), x=xy[:, 0], y=xy[:, 1],
                            phenotype=rng.choice(["A", "B", "C", "D"], size=n)))
    cells = write(args, "cells", obs)
    idx = ["image", "cell"]
    exps = list(obs.image.unique())
    tg = obs.groupby("image")
    fn = function(args.source / "identify.ipynb", "get_windows",
                  dict(X="x", Y="y", tissue_group=tg, exps=exps))
    types = list(obs.phenotype.unique())
    onehot = pd.get_dummies(obs.phenotype)[types].to_numpy(dtype=float)
    windows = np.zeros((n, len(types)), dtype=np.float16)
    with threadpool_limits(limits=1):
        for i, field in enumerate(exps):
            indices = tg.groups[field]
            near = fn((time.time(), i, field, indices), 20)
            assert (near[:, 0] == indices.to_numpy()).all()
            windows[indices] = onehot[near[:, :10]].sum(axis=1)
        km = MiniBatchKMeans(n_clusters=10, random_state=0)
        labels = km.fit_predict(windows)
    out = run(args, "fit", "fit", "--cells", cells, "--python", sys.executable)
    table = pd.read_csv(out / "assignments.tsv", sep="\t")
    assert obs[idx+["phenotype"]].equals(table[idx+["phenotype"]])
    assert np.array_equal(labels, table.neighborhood)
    counts = pd.read_csv(out / "windows.tsv", sep="\t")
    actual = counts.pivot(index="cell", columns="phenotype", values="count").fillna(0)[types]
    assert np.array_equal(actual.to_numpy(), windows)
    prior = onehot.mean(axis=0)
    centers = km.cluster_centers_
    fc = np.log2(((centers+prior)/(centers+prior).sum(axis=1, keepdims=True))/prior)
    check = pd.read_csv(out / "centers.tsv", sep="\t").set_index(["neighborhood", "phenotype"])
    ce = delta(check.center.unstack()[types].to_numpy(), centers)
    fe = delta(check.log2_enrichment.unstack()[types].to_numpy(), fc)
    freq = pd.read_csv(out / "frequencies.tsv", sep="\t")
    comp = pd.crosstab(obs.image, labels, normalize="index")
    frequencies = freq.pivot(index="image", columns="neighborhood", values="frequency")
    pe = delta(frequencies.to_numpy(), comp.to_numpy())

    normal = function(args.source / "ols.ipynb", "normalize", {})
    g = pd.Series(np.arange(len(exps)) % 2, index=exps)
    groups = write(args, "synthetic-groups", pd.DataFrame(dict(image=exps, group=g.values)))
    res = run(args, "models", "enrichment", "--assignments", out / "assignments.tsv", "--groups", groups)
    regression = pd.read_csv(res / "enrichment.tsv", sep="\t")
    assert len(regression) == 40
    overall = normal(pd.crosstab(obs.image, obs.phenotype))
    errors = []
    for k, sub in table.groupby("neighborhood"):
        cond = normal(pd.crosstab(sub.image, sub.phenotype).reindex(columns=types, fill_value=0))
        for t in types:
            row, = regression[(regression.neighborhood == k) & (regression.phenotype == t)].itertuples()
            x = np.column_stack([overall.loc[cond.index, t], g.loc[cond.index], np.ones(len(cond))])
            assert row.n == len(x)
            if len(x) <= 3 or np.ptp(cond[t]) == 0:
                assert row.status == "not_estimable"
                continue
            model = sm.OLS(cond[t].values, x).fit()
            errors.append([abs(row.coefficient-model.params[1]), abs(row.pvalue-model.pvalues[1])])
    assert len(errors) > 25 and np.max(errors) < 1e-8
    return dict(cells=n, images=len(exps), matching_labels=n, max_center_error=ce, max_enrichment_error=fe,
                max_frequency_error=pe, tested_models=len(errors), max_regression_error=float(np.max(errors)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("java", "jar", "source", "work", "receipt"):
        parser.add_argument("--"+flag, type=Path, required=True)
    args = parser.parse_args()
    for name, digest in SHA.items():
        if sha(args.source / name) != digest:
            raise ValueError("Restore the source named in cell-neighborhood.md for " + name)
    args.work.mkdir()
    result = dict(jar_sha256=sha(args.jar), sources=SHA, study=study(args), synthetic=synthetic(args),
                  sklearn=sklearn.__version__, statsmodels=sm.__version__, numpy=np.__version__, pandas=pd.__version__)
    with args.receipt.open("x", encoding="utf8") as f:
        json.dump(result, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    main()
