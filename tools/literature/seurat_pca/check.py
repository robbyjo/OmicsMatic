# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify Seurat PCA and the integration -> scale -> PCA -> Java UMAP workflow."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check(condition, detail):
    if not condition:
        raise ValueError(str(detail))


def rows(path):
    with path.open(encoding="utf-8", newline="") as source:
        return list(csv.reader(source, delimiter="\t"))


def command(args, cwd):
    result = subprocess.run(list(map(str, args)), cwd=cwd, capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(f"{result.args}\n{result.stdout}\n{result.stderr}")
    return result.stderr


def synthetic(root):
    # Fifteen aligned batches, with smooth shared expression structure and batch offsets.
    rng = random.Random(1079)
    with (root / "datasets.tsv").open("w", encoding="utf-8", newline="") as manifest:
        manifest.write("dataset\tfile\n")
        for b in range(15):
            manifest.write(f"d{b}\td{b}.tsv\n")
            with (root / f"d{b}.tsv").open("w", encoding="utf-8", newline="") as table:
                table.write("cell" + "".join(f"\tgene{j}" for j in range(32)) + "\n")
                for i in range(40):
                    vals = [math.exp(1.4 * math.cos(i * .15 - j * .31)
                                     + .85 * math.sin(i * .37 + j) + .3 * math.cos(i * j * .7)
                                     + rng.gauss(0, .21) + .04 * (b % 5) * (j % 3))
                            for j in range(32)]
                    table.write(f"d{b}c{i}" + "".join(f"\t{math.log1p(x * 10000 / sum(vals)):.16g}"
                                                     for x in vals) + "\n")


def compare(actual, reference, columns=None, signs=None):
    a, b = rows(actual), rows(reference)
    check(len(a) == len(b) and len(a) > 1, actual)
    check([r[0] for r in a] == [r[0] for r in b], ("IDs", actual))
    check(all(len(x) == len(a[0]) for x in a) and all(len(x) == len(b[0]) for x in b), actual)
    names = columns or b[0][1:]
    check(a[0][1:] == names and a[0][0] == b[0][0], (actual, a[0], b[0]))
    idx = [b[0].index(name) for name in names]
    if signs is None:
        signs = [1] * len(names)
    delta = [abs(float(x[j+1]) - signs[j] * float(y[k]))
             for x, y in zip(a[1:], b[1:]) for j, k in enumerate(idx)]
    check(all(math.isfinite(x) and x < 1e-7 for x in delta), (actual, max(delta)))
    return {"n": len(delta), "max_absolute_error": max(delta)}


def compare_pca(dest, expected, pcs):
    a, b = rows(dest / "loadings.tsv"), rows(expected / "loadings.tsv")
    signs = [1 if sum(float(x[j+1]) * float(y[pc]) for x, y in zip(a[1:], b[1:])) > 0 else -1
             for j, pc in enumerate(pcs)]
    names = [f"PC_{p}" for p in pcs]
    result = {name: compare(dest / name, expected / name, names, signs)
              for name in ("scores.tsv", "loadings.tsv")}
    result["centers.tsv"] = compare(dest / "centers.tsv", expected / "centers.tsv")
    ref = rows(expected / "variance.tsv")
    subset = dest.parent / (dest.name + "-variance.tsv")
    with subset.open("w", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter="\t").writerows([ref[i] for i in [0] + pcs])
    result["variance.tsv"] = compare(dest / "variance.tsv", subset)
    return result


def main(args):
    root = args.work.resolve()
    root.mkdir(parents=True, exist_ok=False)
    source = args.source.resolve()
    check(sha(source) == "a4e8bd392a3d97cf239871bed2b4b7f3af16e01453f0a34faf7461715a1d6049",
          "Supply dimensional_reduction.R from Seurat v5.1.0")
    jar = args.jar.resolve()

    def java(name, *params):
        path = root / name
        command([args.java, "-jar", jar, *params, "--out", path, "--no-config", "--no-log"], root)
        check(json.loads((path / "analysis-status.json").read_text())["exit_code"] == 0, name)
        return path

    synthetic(root)
    merged = java("merged", "seurat-groups", "integrate-many", "--datasets", root / "datasets.tsv",
                  "--dims", 5, "--k-anchor", 5, "--k-score", 12, "--k-weight", 12)
    expr = merged / "integrated.tsv"
    scale = java("scale", "seurat-groups", "scale", "--expression", expr, "--normalize", "none")
    ref = root / "reference"
    log = command([args.rscript, "--vanilla", Path(__file__).with_name("reference.R").resolve(),
                   source, expr, ref], root)
    print(log, flush=True)
    report = {"scale": compare(scale / "scaled.tsv", ref / "joint/scaled.tsv"), "fits": {}}
    for case in ("clipped", "pbmc", "joint"):
        scaled = scale / "scaled.tsv" if case == "joint" else ref / case / "scaled.tsv"
        panel = merged / "features.tsv" if case == "joint" else ref / case / "features.tsv"
        if case == "joint":
            check([r[0] for r in rows(panel)[1:]] == rows(scaled)[0][1:], "joint feature order")
        for mode in ("exact", "uncentered"):
            for selection, pcs in [(["--dims", 5], [1, 2, 3, 4, 5]), (["--components", "5,1,3"], [5, 1, 3])]:
                label = f"{case}-{mode}-{selection[0][2:]}"
                dest = java(label, "seurat-groups", "pca", "--scaled", scaled, "--method", mode,
                            "--features", panel, *selection)
                report["fits"][label] = compare_pca(dest, ref / case / mode, pcs)
                if case == "clipped":
                    statuses = [r[2] for r in rows(dest / "features.tsv")[1:]]
                    check(statuses.count("kept") == 24 and all(statuses.count(s) == 1
                          for s in ["missing", "constant", "duplicate"]), label)

    def layout(name, *inputs):
        return java(name, "cell-embed", "--method", "umap", "--engine", "java",
                    "--epochs", 100, "--min-dist", .3, "--init", "random", "--seed", 42, *inputs)

    pcs = root / "joint-exact-dims/scores.tsv"
    mapped = layout("map", "--matrix", pcs, "--metric", "cosine", "--neighbors", 30)
    replay = layout("replay", "--nodes", mapped / "nodes.tsv", "--graph", mapped / "graph.tsv")
    embedding = rows(mapped / "results.tsv")
    ids = [f"d{b}c{i}" for b in range(15) for i in range(40)]
    check(embedding[0] == ["obs_id", "UMAP1", "UMAP2"] and len(embedding) == len(ids)+1, "shape")
    for table in [expr, pcs, mapped / "results.tsv"]:
        check([r[0] for r in rows(table)[1:]] == ids, ("cell order", table))
    check(all(len(r) == 3 and all(math.isfinite(float(x)) for x in r[1:])
              for r in embedding[1:]), "layout")
    check(len({tuple(r[1:]) for r in embedding[1:]}) > 1, "degenerate layout")
    check(rows(replay / "results.tsv") == embedding, "UMAP graph replay")
    report["integration"] = {"batches": 15, "cells": len(ids), "features": 32,
                             "steps": len(rows(merged / "steps.tsv"))-1,
                             "graph_rows": len(rows(mapped / "graph.tsv"))-1,
                             "layout_replayed": True}
    check(report["integration"]["steps"] == 14 and report["integration"]["graph_rows"] > 0,
          report["integration"])
    (root / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print("PASS", len(report["fits"]), "PCA comparisons", report["integration"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--source", required=True, type=Path, help="Seurat v5.1.0 dimensional_reduction.R")
    parser.add_argument("--work", required=True, type=Path, help="new private output directory")
    main(parser.parse_args())
