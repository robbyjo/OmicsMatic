"""Check native SHAPMAT against the unmodified published Python functions."""
import argparse
import csv
import hashlib
from importlib.metadata import version
import json
import os
from pathlib import Path
import subprocess
import tempfile


def compare(a, root):
    for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
        os.environ[key] = "1"
    os.environ.update(MPLCONFIGDIR=str(root), NUMBA_CACHE_DIR=str(root), MPLBACKEND="Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    import pandas as pd
    from shapmat import PCA, clustering, clustering_plot
    versions = {pkg: version(pkg) for pkg in ("shapmat", "scikit-learn", "shap", "numpy", "scipy", "pandas")}
    if versions["shapmat"] != "0.1.5" or versions["scikit-learn"] != "1.2.2":
        raise ValueError("Install the reference requirements")
    hashes = {}
    for module, expected in [
        (PCA, "faaaf4b8615bcac99b0319dd1a92834b80c2733f2f7e4e1129d827dfb8fad42a"),
        (clustering, "26f7e443bf509ed6f74a59d7e9d479d769fa02c4e0a9b6e32cea70326c7853b8"),
        (clustering_plot, "6b04c8731c0ef05d70e7624ee3a2bcd966065e2fb3559bedc65c1838dd22fff7"),
    ]:
        path = Path(module.__file__)
        hashes[path.name] = hashlib.sha256(path.read_bytes()).hexdigest()
        if hashes[path.name] != expected:
            raise ValueError("Unexpected source for " + path.name)
    results = {}
    for name, n, p, k, scale, seed in [
        ("full", 73, 9, 4, False, 0), ("standard", 64, 7, 3, True, 91),
        ("wide", 58, 504, 4, False, 5), ("tall", 508, 18, 4, False, 23)
    ]:
        rng = np.random.RandomState(102 + p)
        index = [f"s{i:04d}" for i in range(n)]
        x = pd.DataFrame((rng.normal(size=(n, 3)) @ rng.normal(size=(3, p)) +
                          rng.normal(scale=0.12, size=(n, p))) * np.linspace(.1, 1, p),
                         index=index, columns=[f"x{j}" for j in range(p)])
        y = pd.Series((np.arange(n) % 4 != 1).astype(int), index=index, name="case")
        path, output = root / (name+".tsv"), root / name
        pd.concat([y, x], axis=1).to_csv(path, sep="\t", index_label="sample")
        pca = PCA.customPCA(x, None, scale=scale)
        pc = pca.PCA_scores()
        variance = pca.cumulative_explained_variance()
        fitted = clustering.shap_clustering(pc, y).kmeans(k)
        np.random.seed(seed)
        clustering_plot.plot_elbow_method(fitted)
        elbow = plt.gca().lines[0].get_ydata()
        plt.close("all")
        subprocess.run([a.java, "-jar", a.jar, "shapmat", "cluster", "--input", path, "--out", output,
                        "--scale", str(scale).lower(), "--clusters", str(k), "--elbow-seed", str(seed),
                        "--no-log", "--no-config"], cwd=root, check=True, timeout=180)

        def table(file):
            return pd.read_csv(output / file, sep="\t", index_col=0, quoting=csv.QUOTE_MINIMAL)
        scores, labels = table("scores.tsv"), table("clusters.tsv")
        if not pc.index.equals(scores.index) or not fitted.index.equals(labels.index):
            raise ValueError("Row selection or order changed")
        np.testing.assert_array_equal(labels["cluster"], fitted["cluster"])
        curve = table("elbow.tsv")
        np.testing.assert_array_equal(curve.index, np.arange(1, 11))
        diffs = {}
        for label, actual, expected in [
            ("scores", scores.values, pc.values), ("variance", table("variance.tsv").values, variance.values[:, 1:].astype(float)),
            ("wcss", curve["wcss"].values, elbow),
            ("case_scores", labels[["PC1", "PC2"]].values, fitted[["PC1", "PC2"]].values)
        ]:
            np.testing.assert_allclose(actual, expected, atol=1e-9, rtol=1e-9, err_msg=name+" "+label)
            diffs[label] = float(np.max(np.abs(actual - expected)))
        results[name] = dict(samples=n, features=p, matched_labels=len(labels), clusters=k, scale=scale,
                             elbow_seed=seed, matched_wcss=len(elbow), maximum_absolute_errors=diffs)
    with a.jar.open("rb") as stream:
        return dict(jar_sha256=hashlib.file_digest(stream, "sha256").hexdigest(), versions=versions,
                    source_sha256=hashes, results=results, data="synthetic signed feature attributions")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.jar = args.jar.resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="shapmat-") as temp:
        record = compare(args, Path(temp))
    with args.out.open("x", encoding="utf-8", newline="\n") as result:
        json.dump(record, result, sort_keys=True, indent=2, allow_nan=False)
        result.write("\n")
