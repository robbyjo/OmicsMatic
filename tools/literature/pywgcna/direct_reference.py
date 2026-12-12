"""Run independent PyWGCNA 2.2.1 source controls on observational expression matrices."""
import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import time
import warnings

import numpy as np
import pandas as pd
from PyWGCNA import WGCNA


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, sort_keys=True, allow_nan=False) + "\n")


def write_table(path, frame, label):
    frame.to_csv(path, sep="\t", index_label=label, na_rep="NaN", float_format="%.17g")


def expression_file(path):
    return pd.read_csv(path, sep="\t", index_col=0, dtype={"sample": str},
                       keep_default_na=False, float_precision="round_trip")


def make_examples(output):
    output.mkdir()
    rng = np.random.default_rng(98217)
    samples, modules, genes = 64, 5, 26
    signals = rng.normal(size=(samples, modules))
    observations = {}
    for module in range(modules):
        for index in range(genes):
            observations[f"module{module + 1}_gene{index + 1:02d}"] = (
                8.0 + signals[:, module] * rng.uniform(0.65, 1.6)
                + rng.normal(0, rng.uniform(0.14, 0.44), samples)
            )
    for index in range(12):
        observations[f"unstructured_{index + 1:02d}"] = rng.uniform(2, 10, samples)
    observations["below_TPM_cutoff"] = rng.uniform(0.0, 0.9, samples)
    frame = pd.DataFrame(observations, index=[f"sample{i:03d}" for i in range(samples)])
    frame.index = ["001", "NA", *frame.index[2:]]
    frame.rename(columns={"module1_gene01": "GeneCase", "module1_gene02": "genecase"}, inplace=True)
    write_table(output / "coexpression.tsv", frame, "sample")
    x = np.arange(1., 9.)
    edge = pd.DataFrame({"increasing": x, "decreasing": 9-x, "scaled": 3*x,
                         "constant": np.full(len(x), 4.), "mixed": [3, 1, 4, 7, 2, 8, 6, 5]},
                        index=[f"edge{i}" for i in range(len(x))])
    write_table(output / "edge.tsv", edge, "sample")


def tutorial_panel(source, output):
    """Keep all rows and the 512 highest-variance genes with strict source TPM eligibility."""
    matrix = pd.read_csv(source, index_col=0, float_precision="round_trip")
    eligible = matrix.loc[:, (matrix > 1).any(axis=0)]
    variances = eligible.var(ddof=1).sort_values(ascending=False, kind="stable")
    chosen = set(variances.index[:512])
    panel = matrix.loc[:, [gene for gene in matrix.columns if gene in chosen]]
    write_table(output, panel, "sample")
    print("full, eligible, selected", matrix.shape, eligible.shape, panel.shape)


def modules(source, output, min_size, fitted_network=None):
    output.mkdir()
    started = time.monotonic()
    frame = expression_file(source)
    settings = {} if min_size is None else {"minModuleSize": min_size}
    model = WGCNA(name="independent", geneExp=frame, save=False, **settings)
    model.preprocess(show=False)
    initial = {"samples": frame.shape[0], "genes": frame.shape[1],
               "retained_samples": model.datExpr.n_obs, "retained_genes": model.datExpr.n_vars,
               "min_module_size": model.minModuleSize}
    write_json(output / "preprocess.json", initial)
    model.findModules()
    if fitted_network is not None:
        export_fitted_network(model, fitted_network)
    genes = model.datExpr.var[["dynamicColors", "moduleColors", "moduleLabels"]].copy()
    genes.columns = ["dynamic_color", "module_color", "module_label"]
    write_table(output / "modules.tsv", genes, "gene")
    eigengenes = model.MEs.copy()
    if list(eigengenes.index) != list(model.datExpr.obs_names):
        raise RuntimeError("Upstream eigengene row identities differ from source sample identities")
    write_table(output / "eigengenes.tsv", eigengenes, "sample")
    model.sft.to_csv(output / "soft-threshold.tsv", sep="\t", index=False, float_format="%.17g")
    write_json(output / "result.json", {
        **initial, "version": importlib.metadata.version("PyWGCNA"),
        "elapsed_seconds": round(time.monotonic()-started, 3), "input_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
        "selected_power": int(model.power), "soft_threshold_candidates": len(model.sft),
        "dynamic_sizes": genes.dynamic_color.value_counts().to_dict(),
        "final_sizes": genes.module_color.value_counts().to_dict(), "eigengenes": list(eigengenes.columns)
    })


def export_fitted_network(model, output):
    output.mkdir()
    expression = model.datExpr.to_df()
    write_table(output / "prepared-expression.tsv", expression, "sample")
    prefix = f"p{model.power}-{model.networkType.replace(' ', '-')}"
    adjacency = WGCNA.adjacency(expression, adjacencyType=model.networkType, power=model.power)
    labels = expression.columns
    def write(stem, matrix):
        write_table(output / f"{prefix}-{stem}.tsv", pd.DataFrame(np.asarray(matrix), index=labels, columns=labels), "gene")
    write("adjacency", adjacency)
    tom = WGCNA.TOMsimilarity(adjacency, TOMType=model.TOMType, TOMDenom="min")
    fitted_adjacency = model.adjacency
    fitted_tom = model.TOM
    if not (list(fitted_adjacency.index) == list(fitted_adjacency.columns) == list(fitted_tom.index)
            == list(fitted_tom.columns) == list(labels)):
        raise ValueError("Fitted network axes differ from the source expression")
    np.testing.assert_array_equal(adjacency, fitted_adjacency.to_numpy())
    np.testing.assert_array_equal(tom.to_numpy(), fitted_tom.to_numpy())
    write("adjacency-after", fitted_adjacency)
    write(f"tom-{model.TOMType}-min", fitted_tom)
    write_json(output / "verified.json", {"samples": len(expression), "genes": len(labels), "power": int(model.power),
        "network_type": model.networkType, "TOM_type": model.TOMType, "TOM_denominator": "min",
        "direct_and_stored_post_TOM_adjacency_identical": True, "direct_and_stored_TOM_identical": True,
        "ordered_gene_labels_identical": True})


def network(source, output):
    output.mkdir()
    frame = expression_file(source)
    cases = []
    for power in (2, 6):
        for network_type in ("unsigned", "signed", "signed hybrid"):
            prefix = f"p{power}-{network_type.replace(' ', '-')}"
            with warnings.catch_warnings(record=True) as reported:
                warnings.simplefilter("always")
                adjacency = WGCNA.adjacency(frame, adjacencyType=network_type, power=power)
            def save(stem, values):
                write_table(output / f"{prefix}-{stem}.tsv",
                            pd.DataFrame(np.asarray(values), index=frame.columns, columns=frame.columns), "gene")
            save("adjacency", adjacency)
            for denominator in ("min", "mean"):
                for tom_type in ("unsigned", "signed"):
                    mutable = adjacency.copy()
                    tom = WGCNA.TOMsimilarity(mutable, TOMType=tom_type, TOMDenom=denominator)
                    save(f"tom-{tom_type}-{denominator}", tom)
                    assert np.isfinite(tom).all().all() and (np.diag(mutable) == 0).all()
                save("adjacency-after", mutable)
            cases.append({"power": power, "network": network_type, "TOM_types": ["unsigned", "signed"],
                          "TOM_denominators": ["min", "mean"], "pre_TOM_NaNs": int(np.isnan(adjacency).sum()),
                          "source_warnings": sorted({str(w.message) for w in reported})})
    write_json(output / "network.json", {"version": importlib.metadata.version("PyWGCNA"),
               "shape": list(frame.shape), "cases": cases, "input_sha256": hashlib.sha256(source.read_bytes()).hexdigest()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="operation", required=True)
    fixture = sub.add_parser("fixture")
    fixture.add_argument("out", type=Path)
    for op in ("network", "modules", "tutorial-panel"):
        entry = sub.add_parser(op)
        entry.add_argument("input", type=Path)
        entry.add_argument("out", type=Path)
        if op == "modules":
            entry.add_argument("--min-module-size", type=int)
            entry.add_argument("--fitted-network", type=Path)
    args = parser.parse_args()
    if args.operation == "fixture":
        make_examples(args.out)
    elif args.operation == "network":
        network(args.input, args.out)
    elif args.operation == "modules":
        modules(args.input, args.out, args.min_module_size, args.fitted_network)
    else:
        tutorial_panel(args.input, args.out)
