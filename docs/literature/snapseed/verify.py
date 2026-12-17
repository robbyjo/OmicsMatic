"""Compare Java to the original snapseed functions using the paper's public hierarchy and synthetic cells."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

COMMIT = "1aab64bff950f7770d6edaf2f1c904820da73e73"
SHA = {
    "__init__.py": "d23d3af8127f53102f67f98dc62a2694b882fffa9260af46c770461cf95da7b2",
    "annotate.py": "177b6cbba358dfc484a54efa20e5c7a9770c54044a2631596157aadbfe6a3bb5",
    "auroc.py": "5362c950a71195ab05ba3ed027479380bd170baa5be9342a28cf46f66cd9fcbe",
    "markers.py": "d13d05d612696f85216a0a6435c2339e0f98ecad1a5f5aa41297714dd1d032a0",
    "trinarize.py": "0ea29407d88fcd2785c6847f590d17ca34bb2033d3e7f191fb72e73b897288d0",
    "utils.py": "a4ebd8d6839208cd54071a9aa816f2592c234a117efbc714b0f9298f0ea5ddf3",
}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def read(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def original(base, source, markers):
    import numpy as np
    import pandas as pd
    import yaml
    from anndata import AnnData
    sys.path.insert(0, str(source))
    import snapseed
    paths, genes = [], set()
    data = yaml.safe_load(markers.read_text(encoding="utf-8"))

    def descend(nodes, path):
        for node in nodes.values():
            genes.update(node["marker_genes"])
            here = path + [node["marker_genes"]]
            if "subtypes" in node:
                descend(node["subtypes"], here)
            else:
                paths.append(here)

    descend(data, [])
    genes = sorted(genes)
    groups, matrix = [], []
    # Two independent clusters per leaf, 12 cells per cluster.
    rng = np.random.default_rng(530)
    for path in paths:
        for replicate in range(2):
            block = np.zeros((12, len(genes)), dtype="float32")
            for i, terms in enumerate(path):
                for gene in sorted(set(terms)):
                    block[:, genes.index(gene)] += rng.integers(2, 6, size=12) + int(i == 0)
            groups.extend([str(len(matrix)+1)] * len(block))
            matrix.append(block)
    values = np.vstack(matrix)
    ann = AnnData(values, obs=pd.DataFrame({"cluster":groups}, index=["s"+str(i) for i in range(len(groups))]),
                  var=pd.DataFrame(index=genes))
    with (base/"counts.tsv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["cell","cluster",*genes])
        for i, (group,row) in enumerate(zip(groups, values)):
            writer.writerow(["s"+str(i),group,*row.astype(int)])
    result = snapseed.annotate_hierarchy(ann, data, "cluster", method="auroc", min_expr=0,
                                         expr_weight=1, auc_weight=1, marker_summary_fun="max")
    result["assignments"].to_csv(base/"labels.tsv", sep="\t", index_label="cluster")
    metrics = pd.concat([x.assign(level=level) for level,x in result["metrics"].items()])
    metrics.to_csv(base/"metrics.tsv", index=False, sep="\t", na_rep="NaN")
    extra = pd.DataFrame({"cluster":["L"]*5+["R"]*5}, index=[str(i) for i in range(10)])
    matrix = np.array([[1,3]]+[[1,0]]*4+[[2,0]]*5, dtype="float32")
    obs = AnnData(matrix,obs=extra,var=pd.DataFrame(index=["G1","G2"]))
    one = snapseed.annotate_hierarchy(obs, {"Z":{"marker_genes":["G2"]}}, "cluster", min_expr=0.2)

    one["assignments"].to_csv(base/"threshold.tsv", sep="\t", index_label="cluster")
    both = snapseed.annotate_hierarchy(obs, {"Z":{"marker_genes":["G2"]}, "A":{"marker_genes":["G1"]}},
                                         "cluster", min_expr=0)
    both["metrics"]["level_1"].to_csv(base/"small-ref.tsv", index=False, sep="\t")
    with (base/"small.tsv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["cell","cluster","G1","G2"])
        for i, row in enumerate(matrix):
            writer.writerow([str(i),extra.cluster.iloc[i],*row.astype(int)])


def verify_hierarchy(base, markers, run):
    out = run("notebook", 0, base/"counts.tsv", markers)
    expected = read(base/"metrics.tsv")
    actual = read(out/"metrics.tsv")
    key = lambda row: (row["cluster"],row["level"])
    by_key = {key(row):row for row in actual}
    check(len(actual) == len(expected) == len(by_key) == 250, "metric table size")
    error = dict(auc=0.0,expr=0.0,score=0.0)
    for row in expected:
        test = by_key[key(row)]
        check(row["class"] == test["class"], ("assignment",key(row)))
        for metric in error:
            delta = abs(float(test[metric])-float(row[metric]))
            check(math.isfinite(delta) and delta <= 2e-6, ("metric",key(row),metric,delta))
            error[metric] = max(error[metric],delta)
    labels = {r["cluster"]:r for r in read(base/"labels.tsv")}
    observed = read(out/"assignments.tsv")
    check(len(labels) == len(observed) == 76, "cluster count")
    check({r["cluster"]:r for r in observed} == labels, "raw hierarchy")
    cells = read(out/"cells.tsv")
    check(len(cells) == 912, "cell count")
    for inp, row in zip(read(base/"counts.tsv"),cells,strict=True):
        check(inp["cell"] == row["cell"] and inp["cluster"] == row["cluster"], "cell order")
        label = ""
        for i in range(1,6):
            column = "level_"+str(i)
            label = labels[row["cluster"]][column] or label
            check(row[column] == label, ("carried label",row["cell"],column))
    return dict(clusters=len(labels), cells=len(cells), matched_levels=len(expected), max_absolute_error=error)


def controls(base, run):
    p = base/"small.tsv"
    ys = base/"small.yaml"
    ys.write_text("Z: {marker_genes: [G2]}\nA: {marker_genes: [G1]}\n", encoding="utf-8")
    notebook = run("small", 0, p, ys)
    product = run("product", 0, p, ys, "--rule", "product")
    ref = read(base/"small-ref.tsv")
    for row, test in zip(read(notebook/"metrics.tsv"),ref,strict=True):
        check(row["cluster"] == test["cluster"] and row["class"] == test["class"],"two-class assignment")
        for name in ("score","auc","expr"):
            check(abs(float(row[name])-float(test[name])) <= 2e-6, name)
    left = read(product/"metrics.tsv")[0]
    check(ref[0]["class"] == "A" and left["class"] == "Z" and abs(float(left["score"])-0.12)<1e-6,
          "paper product vs package score")
    ys.write_text("Z: {marker_genes: [G2]}\n", encoding="utf-8")
    masked = run("mask", 0, p, ys, "--min-expr", "0.2")
    expected = read(base/"threshold.tsv")
    call = read(masked/"assignments.tsv")
    check([r["cluster"] for r in call if r["level_1"]] == [r["cluster"] for r in expected],"threshold equality")
    run("missing", 3, p, base/"absent.yaml")
    run("invalid", 2, p, ys, "--min-expr", "2")


def main():
    parser = argparse.ArgumentParser()
    for arg in ["work","source","markers","java","jar","receipt"]:
        parser.add_argument("--"+arg, required=True,type=Path)
    parser.add_argument("--python", type=Path)
    opts = parser.parse_args()
    base, source, markers, jar = [f.resolve() for f in (opts.work,opts.source,opts.markers,opts.jar)]
    for name,h in SHA.items():
        check(digest(source/"snapseed"/name) == h, name)
    check(digest(markers) == "b7f8a940addcfb1597aa7da9cedde865e5fbdeab4ca7b89e5ee7f9e66bc3aaf4","hierarchy digest")
    base.mkdir()
    py = opts.python or source/"tools"/("Scripts/python.exe" if os.name=="nt" else "bin/python")
    env = dict(os.environ,JAX_PLATFORMS="cpu", JAX_ENABLE_X64="false", OPENBLAS_NUM_THREADS="1",
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", MPLCONFIGDIR=str(base/"mpl"),
               NUMBA_CACHE_DIR=str(base/"numba"))
    subprocess.run([py.resolve(), "-I", "-B", Path(__file__).resolve(), "reference", base, source, markers],
                   cwd=base,check=True,env=env,timeout=600)
    checks = {}

    def run(name, rc, expression, hierarchy, *args):
        out = base/name
        p = subprocess.run([opts.java.resolve(), "-jar", jar, "snapseed", "annotate",
                            "--expression",expression,"--markers",hierarchy,*args,
                            "--out",out,"--no-log","--no-config"],cwd=base,capture_output=True,timeout=90)
        check(p.returncode==rc, (name,p.stderr[-390:]))
        check(json.loads((out/"analysis-status.json").read_bytes())["exit_code"] == rc,name)
        if rc:
            check(not list(out.glob("*.tsv")), "partial output")
            check(("FAIL2" if rc == 2 else "SKIP3") in (out/"WARNINGS.md").read_text(),name)
        checks[name] = rc
        return out

    report = dict(jar_sha256=digest(jar), source_commit=COMMIT, source_sha256=SHA,
                  public_hierarchy_sha256=digest(markers), synthetic=verify_hierarchy(base,markers,run))
    controls(base, run)
    report["exit_codes"] = checks
    with opts.receipt.open("x",encoding="utf-8") as stream:
        json.dump(report, stream, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    if sys.argv[1:2] == ["reference"]:
        original(*(Path(v) for v in sys.argv[2:]))
    else:
        main()
