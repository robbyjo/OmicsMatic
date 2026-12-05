"""Score original public DeepRVAT demonstration inputs and pass both result formats through SEAK."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import zipfile

import h5py
import numpy as np
import pandas as pd
from seak import scoretest


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def prepare(root):
    archive = root / "author-example.zip"
    if sha(archive) != "00727de93729bc4b1caf03552a74b38d38d05d20120f557b642c81f99de4a18b":
        raise ValueError("Restore the exact author example source archive.")
    with zipfile.ZipFile(archive) as z:
        for name in ("genotypes.h5", "variants.parquet", "annotations.parquet", "protein_coding_genes.parquet", "phenotypes.parquet"):
            target = root / name
            if not target.exists():
                with z.open("example/" + name) as src, target.open("xb") as out:
                    shutil.copyfileobj(src, out)
            with z.open("example/" + name) as src:
                if hashlib.sha256(src.read()).hexdigest() != sha(target):
                    raise ValueError("Local example input and original ZIP member differ.")
    with h5py.File(root / "genotypes.h5", "r") as src:
        ids = list(src["samples"].asstr()[:32])
        if not (root / "first32.h5").exists():
            with h5py.File(root / "first32.h5", "x") as dest:
                for n in src:
                    dest.create_dataset(n, data=src[n][:32], dtype=src[n].dtype)
        with h5py.File(root / "first32.h5", "r") as d:
            if any(not np.array_equal(d[n][:], src[n][:32]) for n in src):
                raise ValueError("Control genotype rows disagree with the verified source.")
    ph = pd.read_parquet(root / "phenotypes.parquet")
    ph.index = ph.index.astype(str)
    s = ph.loc[ids, ["Calcium", "age"]].copy().rename(columns={"Calcium": "phenotype"})
    s.index.name = "sample_id"
    s.to_csv(root / "samples.tsv", sep="\t", float_format="%.17g", na_rep="NA")
    return s


def main(a):
    if sha(a.jar) != a.jar_sha256:
        raise ValueError("Qualifying JAR hash mismatch.")
    R = a.work
    s = prepare(R)
    out = a.output
    out.mkdir(parents=True, exist_ok=False)
    java = ["java", "-XX:ActiveProcessorCount=1", "-Xmx512m", "-jar", str(a.jar)]
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")

    def invoke(key, cmd):
        with (out / (key + ".log")).open("wb") as log:
            subprocess.run(java + cmd + ["--out", str(out / key)], stdout=log, stderr=subprocess.STDOUT, env=env, check=True)
        return out / key / "results"

    orig = invoke("source", ["deeprvat", "score", "--genotypes", str(R / "first32.h5"), "--genes",
                             str(R / "protein_coding_genes.parquet"), "--variants", str(R / "variants.parquet"),
                             "--annotations", str(R / "annotations.parquet"), "--export-native-inputs", "true",
                             "--python", a.python, "--grouping", "source"])
    native = invoke("java", ["deeprvat", "score-native", "--inputs", str(orig / "native-inputs"), "--models",
                            str(a.models), "--grouping", "source"])
    ax = pd.read_csv(orig / "samples.tsv", sep="\t", dtype=str).sample_id.tolist()
    genes = pd.read_csv(orig / "genes.tsv", sep="\t", dtype=str).gene_id.tolist()
    means = np.load(orig / "mean-burden.npy", allow_pickle=False)
    if ax != s.index.tolist():
        raise ValueError("Original scoring sample axis changed.")
    selected = np.argsort(-np.std(means.astype(float), axis=0), kind="stable")[:6]
    labels = [genes[i] for i in selected]
    sets = out / "sets.tsv"
    sets.write_text("set_id\tfeature_id\n" + "".join("test-%d\t%s\n" % (i, gene) for i, gene in enumerate(labels)))
    pairs = pd.read_csv(native / "burdens.tsv", sep="\t", dtype={"sample_id": str, "gene_id": str}, float_precision="round_trip")
    native_means = pairs.pivot(index="sample_id", columns="gene_id", values="mean").loc[ax, labels].to_numpy()
    eligible = s.phenotype.notna().values
    y = s.phenotype.values[eligible, None]
    x = s.age.values[eligible, None].astype(float)
    null = scoretest.ScoretestNoK(y, x)
    all_metrics = {}
    oracle_by_upstream = {}
    for label, matrix, bundle in [("source", means[:, selected].astype(float), orig),
                                  ("java", native_means, native)]:
        wide = pd.DataFrame(matrix, index=ax, columns=labels)
        wide.index.name = "sample_id"
        wide_file = out / (label + "-selected.tsv")
        wide.to_csv(wide_file, sep="\t", float_format="%.17g")
        oracle = []
        for col in matrix.T:
            g = col[eligible, None]
            q, _ = null._score(g)
            coef = null.coef(g)
            oracle.append([float(q), float(null.pv_alt_model(g)), float(coef["beta"][0, 0]), float(coef["var_beta"][0, 0])])
        oracle = np.array(oracle)
        oracle_by_upstream[label] = oracle
        for route in ("test", "test-native"):
            tables = []
            for kind, flag, arg in (("bundle", "--deeprvat", bundle.parent), ("scores", "--scores", wide_file)):
                options = ["seak", route, "--samples", str(R / "samples.tsv"), flag, str(arg),
                           "--sets", str(sets), "--trait", "quantitative", "--covariates", "age", "--method", "auto"]
                if route == "test":
                    options.extend(["--python", a.python])
                p = invoke(label + "-" + route + "-" + kind, options)
                f = pd.read_csv(p / "tests.tsv", sep="\t", float_precision="round_trip").set_index("set_id")
                if set(f.status) != {"reported"} or set(f.n_samples) != {int(eligible.sum())}:
                    raise AssertionError("Sample intersection or reported status changed.")
                tables.append(f.loc[["test-%d" % i for i in range(len(labels))], ["statistic", "p_value", "beta", "variance"]].to_numpy())
            if not np.allclose(tables[0], tables[1], rtol=1e-10, atol=2e-13):
                raise AssertionError("Bundle and explicit TSV routes disagree.")
            if not np.allclose(tables[0], oracle, rtol=3e-9, atol=2e-13):
                raise AssertionError("Association differs from direct original SEAK.")
            all_metrics[label + "-" + route] = {"set_rows": len(labels),
                "maximum_absolute_difference_bundle_vs_tsv": np.max(np.abs(tables[0] - tables[1]), axis=0).tolist(),
                "maximum_absolute_difference_bundle_vs_upstream": np.max(np.abs(tables[0] - oracle), axis=0).tolist()}
    result = {"jar_sha256": a.jar_sha256, "data": "Public randomly generated DeepRVAT author example. First 32 samples "
              "and all original annotations and models; six genes of highest original mean-score variation selected before "
              "association testing. Synthetic Calcium phenotype adjusted for age.",
              "input_samples": len(s), "observed_outcomes": int(eligible.sum()), "scored_genes": len(genes),
              "selected_genes": len(labels), "grouping": "source", "test_engines": ["test", "test-native"],
              "downstream_metric_order": ["statistic", "p_value", "beta", "variance"], "comparisons": all_metrics,
              "maximum_absolute_difference_in_selected_source_vs_native_mean_score": float(np.max(np.abs(means[:, selected] - native_means))),
              "maximum_absolute_direct_SEAK_difference_between_forward_engines":
                  np.max(np.abs(oracle_by_upstream["source"] - oracle_by_upstream["java"]), axis=0).tolist()}
    a.receipt.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "jar", "output", "models", "receipt"):
        p.add_argument("--" + name, required=True, type=Path)
    p.add_argument("--python", required=True)
    p.add_argument("--jar-sha256", required=True)
    main(p.parse_args())
