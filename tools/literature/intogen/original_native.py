"""Compare public packaged ballot and weighted-rank operations to the original v2023 functions.

The two top sizes test study settings. The prostate case supplies only the genuine
released method result. The other six input tables have a header and zero rows.
All intermediate per-gene and per-sample tables stay on the analysis host.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
from original_combination import METHODS, EXTRA, WORKFLOW_ORDER


def java(jar, mode, flags, out):
    command = ["java", "-jar", str(jar), "intogen", mode, *map(str, flags), "--out", str(out)]
    with out.with_suffix(".log").open("w") as stream:
        subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)


def table(path):
    compression = "gzip" if path.suffix in (".gz", ".step2", ".step3", ".step1b") else None
    return pd.read_csv(path, sep="\t", compression=compression)


def compare_frames(a, b, keys):
    if list(a.columns) != list(b.columns) or a.shape != b.shape:
        raise ValueError(f"Columns or shape differ: {a.shape}, {b.shape}, {list(a.columns)}, {list(b.columns)}")
    if a.duplicated(keys).any() or b.duplicated(keys).any():
        raise ValueError("Output contains duplicate keys")
    a, b = [t.sort_values(keys).reset_index(drop=True) for t in (a, b)]
    worst = {}
    for col in a:
        x, y = a[col], b[col]
        if x.dtype.kind in "iuf" and y.dtype.kind in "iuf":
            if not np.allclose(x, y, rtol=2e-11, atol=2e-14, equal_nan=True):
                raise ValueError("Numerical values differ: " + col)
            finite = np.isfinite(x) & np.isfinite(y)
            worst[col] = float((x[finite] - y[finite]).abs().max()) if finite.any() else 0.0
        else:
            if list(x.fillna("<unset>").astype(str)) != list(y.fillna("<unset>").astype(str)):
                raise ValueError("Identifiers or categories differ: " + col)
    return dict(rows=len(a), columns=len(a.columns), exact_keys=True, numeric_max_abs_errors=worst)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("jar", "python", "control", "combination", "prostate", "work", "receipt"):
        p.add_argument("--" + name, type=Path, required=True)
    args = p.parse_args()
    args.work.mkdir(parents=True, exist_ok=False)
    os.environ["INTOGEN_DATASETS"] = str(args.control.resolve() / "datasets")
    from intogen_combination.parser import parse
    from intogen_combination.schulze import optimal_ranking
    from intogen_combination.stouffer_script import trimmed_stouffer_w
    from statsmodels.stats.multitest import multipletests
    cases = []
    for case in ("seven_constructed_methods", "released_prostate_dndscv"):
        folder = args.work / case
        folder.mkdir()
        inputs = {}
        for method in WORKFLOW_ORDER:
            cols = METHODS[method]
            path = args.control / f"{method}.tsv.gz"
            if case == "released_prostate_dndscv":
                if method == "dndscv":
                    path = args.prostate
                else:
                    path = folder / f"{method}.tsv.gz"
                    with gzip.open(path, "wt") as f:
                        f.write("\t".join(list(cols) + EXTRA.get(method, [])) + "\n")
            inputs[method] = str(path.resolve())
        flags = [item for k, v in inputs.items() for item in ("--" + k, v)]
        for n in (40, 100):
            dest = folder / f"ballots-{n}"
            java(args.jar, "ballots-original", ["--python", args.python, "--top", n, *flags], dest)
            rankings, values = parse(number_top=n, strict=True, **inputs)
            expected = pd.DataFrame([(m, g, r) for m, gs in rankings.items() for g, r in gs.items()],
                                    columns=["METHOD", "SYMBOL", "RANK"])
            real_ballots = table(dest / "ballots.tsv")
            checks = {"case": case, "top": n, "ballots": compare_frames(expected, real_ballots, ["METHOD","SYMBOL"])}
            probs = pd.DataFrame([{"SYMBOL": gene, **{f"{typ}_{m}": methods.get(m, (np.nan,np.nan))[i]
                                  for i, typ in enumerate(("PVALUE", "QVALUE")) for m in METHODS}}
                                  for gene, methods in values.items()])
            checks["probabilities"] = compare_frames(probs, table(dest / "pvalues.tsv"), ["SYMBOL"])
            # For the real single-method case, use unit weight for the one observed
            # method and an empty public membership list. This evaluates rankings,
            # without attributing any real gene to COSMIC.
            weight_file = args.combination / "result.step2"
            positive = args.control / "datasets/cgc/cancer_gene_census_parsed.tsv"
            if case == "released_prostate_dndscv":
                private = folder / "technical-datasets/cgc"
                private.mkdir(parents=True, exist_ok=True)
                positive = private / "cancer_gene_census_parsed.tsv"
                positive.write_text("Gene Symbol\tcancer_type\n")
                weight_file = folder / "single.weights.tsv"
                pd.DataFrame([{**{m: float(m == "dndscv") for m in METHODS}, "Objective_Function":0.}]).to_csv(
                    weight_file, sep="\t", index=False)
            original_datasets = os.environ["INTOGEN_DATASETS"]
            os.environ["INTOGEN_DATASETS"] = str(positive.parent.parent)
            try:
                direct_ranks, _ = optimal_ranking(table(weight_file), rankings.copy(), borda=True)
            finally:
                os.environ["INTOGEN_DATASETS"] = original_datasets
            rank_dir = folder / f"schulze-{n}"
            java(args.jar, "schulze", ["--weights", weight_file, "--ballots", dest/"ballots.tsv", "--cgc", positive], rank_dir)
            observed = table(rank_dir / "ranking.tsv")
            checks["schulze"] = compare_frames(direct_ranks, observed, ["SYMBOL"])
            if case == "seven_constructed_methods" and n == 40:
                checks["original_step3"] = compare_frames(table(args.combination / "result.step3"), observed, ["SYMBOL"])
                score = folder / "stouffer"
                java(args.jar, "stouffer", ["--weights", weight_file, "--pvalues", args.combination / "result.step1b",
                     "--cgc", positive, "--fml", args.control / "oncodrivefml.tsv.gz"], score)
                actual = table(score / "stouffer.tsv")
                orig = table(args.combination / "result.stouffer.out.gz")
                weights = table(weight_file).iloc[0][list(METHODS)].to_numpy(dtype=float)
                vals = np.array([trimmed_stouffer_w(r.copy(), weights) for r in orig[["PVALUE_" + m for m in METHODS]].to_numpy()])
                orig["QVALUE_before_fml"] = multipletests(vals, method="fdr_bh")[1]
                checks["stouffer"] = compare_frames(orig[list(actual.columns)], actual, ["SYMBOL"])
            cases.append(checks)
    with args.receipt.open("x") as out:
        json.dump(dict(status="PASS", source_commit="ac28bb1326985aa49103914ef3c6b8474e063d89",
                       jar_sha256=hashlib.sha256(args.jar.read_bytes()).hexdigest(), cases=cases), out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
