# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline comparison to LaDDR v1.0.0's numerical Python routines. Synthetic matrices only."""
import argparse
import ast
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from typing import Iterator, Tuple

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import pandas as pd
import scipy
import sklearn
import statsmodels.api as sm
from pandas.core.groupby import DataFrameGroupBy
from sklearn.decomposition import PCA
from sklearn.linear_model import LinearRegression

PINS = {
    "models.py": "d31c9a35477ad3c9fedcb0b9a2932a4cb8f60d50f419a2ccb2df9ba3a7865be2",
    "coverage.py": "906b028e3149d46c41c4d2dfbc9b5570d7f522b58804a446d3750acdf1c5e0b5",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def reference(source):
    # Select only the pinned numerical definitions. No package setup, raw-data
    # modules, FPCA dependencies or serialized models are loaded.
    scope = dict(np=np, pd=pd, PCA=PCA, LinearRegression=LinearRegression, Path=Path, sm=sm,
                 Iterator=Iterator, Tuple=Tuple, DataFrameGroupBy=DataFrameGroupBy)
    for file, allowed in [
            ("models.py", {"Model", "subset_pcs_pca"}),
            ("coverage.py", {"CoverageData", "regress_out_phenos_single",
                             "regress_out_phenos_gene", "remove_pcs_from_phenos"})]:
        data = (source/file).read_bytes()
        require(sha256(data).hexdigest() == PINS[file], f"restore the pinned {file}")
        tree = ast.parse(data)
        tree.body = [f for f in tree.body if isinstance(f, (ast.ClassDef, ast.FunctionDef)) and f.name in allowed]
        require({f.name for f in tree.body} == allowed, "upstream definitions")
        for f in tree.body:
            if f.name == "CoverageData":
                f.body = [m for m in f.body if isinstance(m, ast.FunctionDef) and m.name == "by_gene"]
        exec(compile(tree, file, "exec"), scope)
    return scope


def call(root, args, tag, mode, matrix, *extra, expected=0):
    cmd = [args.java.resolve(), "-Xmx256m", "-jar", args.jar.resolve(), "laddr", mode,
           "--input", matrix, *extra, "--out", tag, "--no-log", "--no-config"]
    p = subprocess.run(cmd, cwd=root, capture_output=True, text=True, errors="replace", timeout=120)
    require(p.returncode == expected, f"{tag} returned {p.returncode}\n{p.stdout}\n{p.stderr}")
    dest = root/tag
    require(json.loads((dest/"analysis-status.json").read_bytes())["exit_code"] == expected, "status")
    if expected:
        marker = {2: "FAIL2", 3: "SKIP3"}[expected]
        require(marker in p.stderr and marker in (dest/"WARNINGS.md").read_text(encoding="utf8"), "diagnostic")
        require(not list(dest.glob("*.tsv")), "partial outputs")
    return dest


def matrix(rng, n, dims):
    blocks = []
    for gene, width in dims.items():
        ix = pd.MultiIndex.from_product([[gene], [f"b{i}" for i in range(width)]], names=["gene_id", "bin_id"])
        blocks.append(pd.DataFrame(rng.standard_normal((width, n)), index=ix,
                                   columns=[f"s{i}" for i in range(n)]))
    return pd.concat(blocks)


def by_gene(ref, df):
    cov = ref["CoverageData"]()
    cov.coverage = df
    cov.min_samples_expressed = 0.5
    return cov.by_gene()


def observed(dest, name):
    return pd.read_csv(dest/name, sep="\t", index_col=[0, 1], float_precision="round_trip")


def verify(dest, ref, df, cutoff=0.8, cap=16, trained=None):
    fit = trained is None
    models = {} if fit else trained
    expected, ratios, scales, weights, dimensions = [], [], [], [], {}
    for gene, bins in by_gene(ref, df):
        if fit:
            model = ref["Model"](False, "bin", "discrete")
            model.fit(bins, cutoff, cap)
            if model.model is not None:
                models[gene] = model
        if gene not in models:
            continue
        model = models[gene]
        expected.append(model.transform(bins))
        dimensions[gene] = int(model.model.components_.shape[0])
        ratios.extend(model.model.explained_variance_ratio_)
        scales.extend(model.model.singular_values_)
        weights.extend(model.model.components_.ravel())
    truth = pd.concat(expected)
    result = observed(dest, "phenotypes.tsv")
    require(result.index.equals(truth.index) and result.columns.equals(truth.columns), "phenotype labels")
    comp = observed(dest, "components.tsv")
    require(comp.index.equals(truth.index), "spectrum labels")

    def check_values(a, b):
        a, b = np.asarray(a), np.asarray(b)
        np.testing.assert_allclose(a, b, rtol=1e-9, atol=1e-9)
        return float(np.max(np.abs(a-b)))

    metrics = dict(dimensions=dimensions, scores=int(truth.size),
                   max_score_error=check_values(result, truth),
                   max_variance_ratio_error=check_values(comp.variance_ratio, ratios),
                   max_singular_error=check_values(comp.singular_value, scales))
    if fit:
        metrics["max_loading_error"] = check_values(observed(dest, "model.tsv").loading, weights)
    return models, metrics


def check(root, args):
    rng, ref = np.random.default_rng(181), reference(args.source)
    report = {}
    dims = {"A": 38, "B": 7, "C": 2, "D": 2}
    df = matrix(rng, 81, dims)
    df.loc[("B", "b0"), :] = 1
    df.loc["C", :] = 0
    df.loc["D", :] = 0
    df.loc[("D", "b0"), "s0":"s38"] = 1  # only 39 expressed, floor(0.5 * 81) = 40
    df.to_csv(root/"fit.tsv.gz", sep="\t")
    dest = call(root, args, "fit", "fit", "fit.tsv.gz")
    models, report["default"] = verify(dest, ref, df)
    require(report["default"]["dimensions"]["A"] == 16, "default cap")
    meta = pd.read_csv(dest/"genes.tsv", sep="\t", index_col=0)
    require(meta.loc["B", "model_bins"] == 6 and meta.loc["D", "expressed"] == 39 and
            meta.loc["C", "status"] == meta.loc["D", "status"] == "below_expression", "filter")
    target = matrix(rng, 19, {"A": 38, "B": 7, "E": 3}) * 2.7 + 4
    target = pd.concat([sub.iloc[::-1] for _, sub in target.groupby(level=0)])
    target.to_csv(root/"target.tsv", sep="\t")
    dest = call(root, args, "target", "transform", "target.tsv", "--model", "fit/model.tsv")
    _, report["out_of_sample"] = verify(dest, ref, target, trained=models)

    # Positive numerical measurements and supplied scaling totals. No sequence inputs.
    positive = np.exp(matrix(rng, 52, {"A": 5, "B": 12})+2)
    totals = np.arange(200, 252, dtype=float)
    positive.to_csv(root/"means.tsv", sep="\t")
    pd.DataFrame({"sample_id": positive.columns, "total": totals}).iloc[::-1].to_csv(
        root/"totals.tsv", sep="\t", index=False)
    dest = call(root, args, "scaled", "fit", "means.tsv", "--depths", "totals.tsv",
                "--max-pcs", "0", "--variance", "1")
    normalized = np.log2(positive/(totals/np.median(totals))+8)
    _, report["scaled_full"] = verify(dest, ref, normalized, 1, 0)

    # The same feature in two different genes is never pooled for OLS.
    kdp = matrix(rng, 93, {"A": 3, "B": 4, "C": 4})
    kdp.index.names = ["gene_id", "phenotype_id"]
    kdp.iloc[:, ::-1].to_csv(root/"known.tsv", sep="\t")
    values = matrix(rng, 93, {"A": 6, "B": 8, "D": 3})
    for gene in ("A", "B"):
        values.loc[(gene, "b0")] += 4*kdp.loc[(gene, "b1")]
        values.loc[(gene, "b1")] += 2*kdp.loc[(gene, "b0")]-3*kdp.loc[(gene, "b2")]
    values.to_csv(root/"values.tsv", sep="\t")
    for pcs in (0, 4):
        tag = "residual_"+str(pcs)
        params = ("--kdp-pcs", "0") if pcs == 0 else ()
        dest = call(root, args, tag, "fit", "values.tsv", "--kdp", "known.tsv", *params)
        adjusted = ref["remove_pcs_from_phenos"](kdp, pcs) if pcs else kdp
        predictors = adjusted.groupby(level=0)
        corrected = pd.concat([ref["regress_out_phenos_gene"](block, predictors, gene)
                               for gene, block in values.groupby(level=0)])
        _, report[tag] = verify(dest, ref, corrected)
        changed = int(((corrected-values).abs().max(axis=1) > 1e-10).sum())
        meta = pd.read_csv(dest/"genes.tsv", sep="\t", index_col=0)
        require(0 < changed == meta.bins_regressed.sum() < len(values), "selected KDP effects")
        report[tag]["regressed_bins"] = changed
    call(root, args, "missing", "fit", "absent.tsv", expected=3)
    (root/"bad.tsv").write_text("gene_id\tbin_id\tX\tY\nA\tb0\t0\tNaN\n", encoding="utf8")
    call(root, args, "invalid", "fit", "bad.tsv", expected=2)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "java", "jar", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("--out requires a new file")
    with TemporaryDirectory(dir=args.source) as scratch:
        result = check(Path(scratch), args)
    report = dict(jar_sha256=sha256(args.jar.read_bytes()).hexdigest(), upstream_sha256=PINS,
                  versions=dict(numpy=np.__version__, pandas=pd.__version__, scipy=scipy.__version__,
                                sklearn=sklearn.__version__, statsmodels=sm.__version__),
                  controls=result, missing_input=3, invalid_input=2)
    with args.out.open("x", encoding="utf8") as output:
        json.dump(report, output, allow_nan=False, sort_keys=True, indent=2)
        output.write("\n")


if __name__ == "__main__":
    main()
