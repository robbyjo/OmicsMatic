# SPDX-License-Identifier: GPL-3.0-or-later
"""Check native marker selection against Scanpy 1.13.0 on local Wilcoxon controls."""
import argparse
from collections import Counter
import csv
from pathlib import Path
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.sparse import csr_matrix

from compare import COLUMNS, check, digest, markers, read
import reference as ref


def require(ok, message):
    if not ok:
        raise ValueError(message)


def boundaries(root):
    # Equality at the in-group, outside and float32 log2FC limits, followed
    # by a positive control and a negative effect for absolute comparison.
    x = np.log1p(np.array([
        [9, 0, 0, 0, 0, 0, 0, 0],
        [9, 9, 9, 9, 1, 1, 0, 0],
        [2, 2, 2, 2, 15, 0, 0, 0],
        [5, 5, 5, 0, 0, 0, 0, 0],
        [1, 1, 0, 0, 99, 0, 0, 0],
    ], dtype=np.float64).T)
    ref.generate(root, "boundaries", x, [f"c{i}" for i in range(8)],
                 ["A"] * 4 + ["B"] * 4, ["in", "out", "fold", "up", "down"], target="A")


def rows(path, header=None):
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if header:
            require(tuple(reader.fieldnames) == header, f"Unexpected columns in {path}")
        result = list(reader)
    require(all(None not in row and None not in row.values() for row in result),
            f"Ragged table in {path}")
    return result


def rerank(folder, flags):
    """Recreate the object discarded by reference.generate using round-trip decimals."""
    opts = dict(zip(flags[::2], flags[1::2], strict=True))
    cells = rows(folder / "cells.tsv", ("cell", "group"))
    ids = [c["cell"] for c in cells]
    matrix = rows(folder / "matrix.tsv", ("gene", *ids))
    x = np.array([[r[c] for c in ids] for r in matrix], dtype=np.float64).T
    obs = pd.DataFrame({"group": pd.Categorical([c["group"] for c in cells])}, index=ids)
    a = ad.AnnData(X=csr_matrix(x), obs=obs, var=pd.DataFrame(index=[r["gene"] for r in matrix]))
    a.uns["log1p"] = {"base": float(opts["--log-base"]) if "--log-base" in opts else None}
    sc.tl.rank_genes_groups(
        a, groupby="group", method="wilcoxon", use_raw=False, pts=True,
        groups=[opts["--group"]] if "--group" in opts else "all",
        reference=opts.get("--reference", "rest"), n_genes=None,
        tie_correct=opts.get("--tie-correct") == "true",
        rankby_abs=opts.get("--rankby-abs") == "true",
        corr_method=opts.get("--correction", "benjamini-hochberg"),
        mean_in_log_space=opts.get("--mean-in-log-space", "true") == "true")
    return a


def reference_selection(a, mode):
    ranked = a.uns["rank_genes_groups"]
    groups = ranked["names"].dtype.names
    if mode in ("signed", "absolute"):
        args = ["--filter-markers", "scanpy"]
        settings = {}
        if mode == "absolute":
            settings = dict(min_in_group_fraction=.25, max_out_group_fraction=.5,
                            min_fold_change=1, compare_abs=True)
            args += ["--min-in-group-fraction", "0.25", "--max-out-group-fraction", "0.5",
                     "--min-fold-change", "1", "--compare-abs", "true"]
        sc.tl.filter_rank_genes_groups(a, key_added="checked", **settings)
        filtered = a.uns["checked"]
        passed = set()
        for g in groups:
            for name, value in zip(ranked["names"][g], filtered["names"][g], strict=True):
                if not pd.isna(value):
                    require(name == value, f"Scanpy changed a gene at {g}, {name}")
                    passed.add((g, name))
            for k in COLUMNS[2:6]:
                require(np.array_equal(ranked[k][g], filtered[k][g]), f"Scanpy changed {k}")
        return args, passed

    args = ["--filter-markers", "cutoffs", "--min-fold-change", "0.25",
            "--max-p", "0.05", "--p-column", mode]
    if mode == "adjusted":
        return args, {(g, gene) for g in groups for gene in sc.get.rank_genes_groups_df(
            a, group=g, pval_cutoff=.05, log2fc_min=.25)["names"]}
    # The dataframe helper filters adjusted P only. Raw P is a separate
    # predicate on Scanpy's unfiltered rank_genes_groups results.
    return args, {(g, name) for g in groups for name, p, fc in zip(
        ranked["names"][g], ranked["pvals"][g], ranked["logfoldchanges"][g], strict=True)
        if p < .05 and fc > .25}


def verify(dest, expected, absolute, passed):
    result = dest / "results"
    full = rows(result / "markers.tsv", COLUMNS)
    masked = rows(result / "filtered-markers.tsv", COLUMNS)
    selected = rows(result / "selected-markers.tsv", COLUMNS)
    audit = rows(result / "marker-filter.tsv")
    stats = check(expected, markers(result / "markers.tsv", absolute))
    require(passed <= set(expected), f"Unexpected Scanpy marker in {dest.name}")
    # Scanpy can permute ties. Match score sequences within each group,
    # then verify the mask by original group/gene and the audit by Java rank.
    ranks = Counter()
    scores = {}
    for (g, _), values in expected.items():
        key = values["scores"]
        scores.setdefault(g, []).append(abs(key) if absolute else key)
    accepted = []
    for row, mask, info in zip(full, masked, audit, strict=True):
        g, name = row["group"], row["names"]
        ranks[g] += 1
        score = float(row["scores"])
        key = abs(score) if absolute else score
        require(scores[g][ranks[g] - 1] == key, f"Incorrect rank for {g}, {name}")
        require((info["group"], int(info["rank"]), info["gene"]) == (g, ranks[g], name),
                f"Incorrect audit identity for {g}, {name}")
        keep = (g, name) in passed
        require(info["selected"] == str(keep).lower(), f"Decision at {dest.name}, {g}, {name}")
        require(mask == dict(row, names=name if keep else ""),
                f"Unexpected mask or changed statistics at {dest.name}, {g}, {name}")
        if keep:
            accepted.append(row)
    require(selected == accepted, f"Selected rows or ranks changed in {dest.name}")
    require(len(accepted) == len(passed), f"Selection count mismatch in {dest.name}")
    stats.update(selected=len(passed), rejected=len(full) - len(passed),
                 sha256={k: digest(result / k) for k in (
                     "markers.tsv", "filtered-markers.tsv", "selected-markers.tsv", "marker-filter.tsv")})
    return stats


def compare(args, folder, modes, size):
    flags = read(folder / "args.json")
    absolute = "--rankby-abs" in flags
    expected = markers(folder / "expected.tsv", absolute)
    require(len(expected) == size, f"Incomplete reference in {folder}")
    a = rerank(folder, flags)
    results = {}
    for mode in modes:
        opts, passed = reference_selection(a, mode)
        if folder.name == "boundaries":
            genes = {"up", "down"} if mode == "absolute" else {"up"}
            require(passed == {("A", g) for g in genes}, f"Boundary control changed in {mode}")
        stats = {}
        for fmt in ("tsv", "mtx"):
            dest = args.out / f"{folder.name}-{mode}-{fmt}"
            cmd = [args.java, "-jar", args.jar, "scanpy-tools", "wilcoxon",
                   "--matrix", folder / ("matrix." + fmt), "--cells", folder / "cells.tsv",
                   "--out", dest, *flags, *opts]
            if fmt == "mtx":
                cmd += ["--genes", folder / "genes.tsv"]
            subprocess.run(cmd, check=True, cwd=args.out)
            require(read(dest / "analysis-status.json")["exit_code"] == 0, dest.name)
            require("donor" in (dest / "WARNINGS.md").read_text(encoding="utf-8"),
                    f"Missing donor warning in {dest.name}")
            stats[fmt] = verify(dest, expected, absolute, passed)
        require(stats["tsv"] == stats["mtx"], f"Dense/sparse disagreement for {folder.name}, {mode}")
        results[mode] = dict(stats["tsv"], flags=flags + opts, dense_sparse_identical=True)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    require(ref.VERSION == "1.13.0", f"Expected Scanpy 1.13.0, found {ref.VERSION}")
    args.jar = args.jar.resolve(strict=True)
    args.out = args.out.resolve()
    args.out.mkdir(parents=True)
    sc.settings.n_jobs = 1
    sc.settings.preset = "scanpy-v1"
    src = args.out / "reference"
    subprocess.run([sys.executable, "-B", Path(ref.__file__).resolve(), "--out", src],
                   check=True, cwd=args.out)
    meta = read(src / "meta.json")
    boundaries(src)
    plans = {
        "archived": (240, ["signed", "adjusted", "raw"]),
        "pbmc": (765, ["signed", "adjusted", "raw"]),
        "named": (8, ["signed", "absolute"]),
        "subset": (8, ["signed"]),
        "base2": (24, ["signed", "absolute"]),
        "arithmetic": (8, ["signed"]),
        "boundaries": (5, ["signed", "absolute"]),
    }
    cases = {name: compare(args, src / name, modes, n) for name, (n, modes) in plans.items()}
    checks = [check for case in cases.values() for check in case.values()]
    report = dict(cases=cases, rows=sum(v["rows"] for v in checks),
                  selected=sum(v["selected"] for v in checks),
                  rejected=sum(v["rejected"] for v in checks),
                  conventions="Rows count each filter once across both input formats. Controls are reused.",
                  comparisons=len(checks), java_runs=2 * len(checks),
                  preset="scanpy-v1", python=meta["python"], versions=meta["versions"],
                  sources_sha256=meta["sources_sha256"],
                  reference_manifest_sha256=digest(src / "meta.json"),
                  boundaries_sha256=digest(src / "boundaries/expected.tsv"))
    ref.write_json(args.out / "checks.json", report)


if __name__ == "__main__":
    main()
