#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare native propagation to the pinned SNP2CELL class's statistical methods."""
from typing import Union, Iterable
import argparse
import ast
import gc
import hashlib
import json
import logging
from pathlib import Path
import subprocess
import networkx as nx
import numpy as np
import pandas as pd
import scipy as sp
import statsmodels.api as sm


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha(path):
    result = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b""):
            result.update(chunk)
    return result.hexdigest()


def reference(source):
    check(sha(source) == "e706bb48595da2593f1f94d18722ca3330240836e04b6a03824ae04558cd313b",
          "Supply the unmodified snp2cell_class.py at commit 9d62cfe1163bc4a62d5400a7233960e8417658ca")
    module = ast.parse(source.read_text(encoding="utf8"))
    cls, = [n for n in module.body if isinstance(n, ast.ClassDef) and n.name == "SNP2CELL"]
    methods = {"_check_init", "_defrag_pandas", "_prop_scr", "add_score_statistics", "combine_scores"}
    cls.body = [n for n in cls.body if isinstance(n, ast.FunctionDef) and n.name in methods]
    check(len(cls.body) == len(methods), "Missing reference method")
    # Execute only these complete methods from the hash-verified file. No plotting or Scanpy.
    # Ignore the optional logging decorator without modifying method bodies.
    scope = dict(globals(), add_logger=lambda: lambda method: method)
    exec(compile(ast.Module(body=[cls], type_ignores=[]), str(source), "exec"), scope)
    return scope["SNP2CELL"]()


def draws(seed):
    # Java Random.nextInt(bound), including rejection of incomplete ranges.
    mult = 0x5DEECE66D
    state = (seed ^ mult) & ((1 << 48)-1)
    def pick(bound):
        nonlocal state
        while True:
            state = (state * mult + 11) & ((1 << 48)-1)
            bits = state >> 17
            if not (bound & (bound-1)):
                return (bits * bound) >> 31
            if bits - bits % bound + bound - 1 < 1 << 31:
                return bits % bound
    return pick


def evaluate(obj, matrix, edges, seed, permutations):
    obj.grn = nx.DiGraph()
    obj.grn.add_nodes_from(matrix.index)
    obj.grn.add_weighted_edges_from(edges)
    obj.scores = matrix
    obj.scores_prop = pd.DataFrame(index=matrix.index)
    obj.scores_rand = {}
    pick = draws(seed)
    for column in ["gwas", "marker"]:
        values = matrix[column]
        obj.scores_prop[column] = pd.Series(obj._prop_scr(values.to_dict()))
        samples = []
        for _ in range(permutations):
            order = list(matrix.index)
            for i in reversed(range(1, len(order))):
                j = pick(i+1)
                order[i], order[j] = order[j], order[i]
            samples.append(obj._prop_scr(dict(zip(order, values))))
        obj.scores_rand[column] = pd.DataFrame(samples)
    obj.add_score_statistics(["gwas", "marker"])
    obj.combine_scores([("gwas__zscore", "marker__zscore")])
    return obj.scores_prop


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "work", "receipt", "source"):
        parser.add_argument("--"+name, type=lambda value: Path(value).absolute(), required=True)
    args = parser.parse_args()
    check(not args.receipt.exists(), "Supply a fresh receipt path")
    root = args.work
    root.mkdir(parents=True)
    obj = reference(args.source)
    exits = {}

    def command(name, scores, edges, expected=0):
        out = root/name
        result = subprocess.run([args.java, "-jar", args.jar, "snp2cell", "propagate",
                                 "--scores", scores, "--edges", edges, "--out", out,
                                 "--no-config", "--no-log"], cwd=root, capture_output=True,
                                text=True, timeout=120)
        check(result.returncode == expected, (name, result.stderr))
        check(json.loads((out/"analysis-status.json").read_text())["exit_code"] == expected, name)
        exits[name] = expected
        if expected:
            marker = "FAIL2" if expected == 2 else "SKIP3"
            check(marker in result.stderr and marker in (out/"WARNINGS.md").read_text(), name)
            check(not (out/"results.tsv").exists(), name)
        return out

    idx = pd.Index(list("ABCDEFG"), name="node")
    data = pd.DataFrame(dict(gwas=[6,0,0,13,1,9,3], marker=[0,1,12,1,7,2,0]), index=idx)
    edges = [("C","A",2), ("A","B",1), ("D","E",2), ("F","C",4), ("A","D",3),
             ("C","G",3), ("E","A",8), ("B","E",2), ("D","A",5), ("B","B",1)]
    scores = root/"scores.tsv"
    links = root/"edges.tsv"
    data.to_csv(scores, sep="\t")
    pd.DataFrame(edges, columns=["source","target","weight"]).to_csv(links, sep="\t", index=False)
    out = command("propagate", scores, links)
    observed = pd.read_csv(out/"results.tsv", sep="\t", index_col="node", float_precision="round_trip")
    check(observed.index.equals(idx) and (observed.status == "ok").all(), "Unexpected output nodes")
    direct = evaluate(obj, data, edges, 42, 1000)
    errors = {}
    for name in ["gwas", "marker", "gwas__pval", "marker__pval", "gwas__FDR", "marker__FDR",
                 "gwas__zscore", "marker__zscore", "min(gwas__zscore,marker__zscore)"]:
        if name.endswith("__pval"):
            np.testing.assert_array_equal(observed[name], direct[name])
        np.testing.assert_allclose(observed[name], direct[name], rtol=0, atol=1e-11, err_msg=name)
        errors[name] = float(abs(observed[name]-direct[name]).max())

    constant = root/"constant.tsv"
    data.assign(gwas=1, marker=1).to_csv(constant, sep="\t")
    degenerate = command("constant", constant, links)
    values = pd.read_csv(degenerate/"results.tsv", sep="\t", index_col="node")
    check((values.status == "undefined_z").all() and values.gwas__zscore.isna().all()
          and (values.gwas__pval == 0).all() and (degenerate/"WARNINGS.md").exists(),
          "Ties or undefined variance were mishandled")
    command("missing", scores, root/"absent", 3)
    invalid = root/"invalid.tsv"
    invalid.write_text("source\ttarget\tweight\nA\tX\t1\n", encoding="utf8")
    command("unscored", scores, invalid, 2)
    report = dict(tool="snp2cell", study="R021", seed=42, permutations_per_profile=1000,
                  fixture="synthetic", nodes=len(idx), directed_edges=len(edges),
                  source_sha256=sha(args.source), jar_sha256=sha(args.jar),
                  verifier_sha256=sha(Path(__file__)), max_absolute_errors=errors,
                  versions={mod.__name__:mod.__version__ for mod in (np, nx, sp, pd, sm)},
                  undefined_ties=len(values), exits=exits, exit_codes=sorted(set(exits.values())))
    with args.receipt.open("x", encoding="utf8", newline="\n") as stream:
        print(json.dumps(report, sort_keys=True, indent=2), file=stream)
    print(report)


if __name__ == "__main__":
    main()
