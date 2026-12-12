# SPDX-License-Identifier: GPL-3.0-or-later
"""Execute the installed PyWGCNA 2.2.1 module workflow and preserve its labelled outputs."""
import argparse
import gzip
import hashlib
import importlib.metadata as metadata
import json
import math
from pathlib import Path
import platform
import sys
import traceback

PIN = "2.2.1"
FILES = {"wgcna.py": "29e2bee5527ab1adf4875502905a4302d6c9301d0eebc27ebbcdaf3db8e0756d",
         "geneExp.py": "72fcbd3a0ca97df440b35f2a7e2c02e57a0774ba72f9cc34d4b6a4171a78f2ce"}
INSTALL = "Use --python from an environment with the official PyWGCNA==2.2.1 and its dependencies. " \
          "Install with python -m pip install PyWGCNA==2.2.1, then retry with a new --out."


class Prerequisite(Exception):
    pass


def load_package():
    try:
        installed = metadata.version("PyWGCNA")
        if installed != PIN:
            raise Prerequisite(f"Found PyWGCNA {installed}. {INSTALL}")
        import PyWGCNA
        root = Path(PyWGCNA.__file__).parent
        for name, expected in FILES.items():
            if hashlib.sha256((root / name).read_bytes()).hexdigest() != expected:
                raise Prerequisite(f"PyWGCNA {name} differs from the published 2.2.1 source. {INSTALL}")
        return PyWGCNA
    except Prerequisite:
        raise
    except (Exception, SystemExit) as issue:
        raise Prerequisite(f"PyWGCNA could not load: {issue}. {INSTALL}") from issue


def arguments():
    parser = argparse.ArgumentParser(exit_on_error=False)
    parser.add_argument("--expression", type=Path, required=True)
    parser.add_argument("--tpm-cutoff", type=float, default=1.0)
    parser.add_argument("--powers", default="1,2,3,4,5,6,7,8,9,10,11,13,15,17,19")
    parser.add_argument("--r-squared-cut", type=float, default=0.9)
    parser.add_argument("--mean-cut", type=float, default=100.0)
    parser.add_argument("--network-type", choices=["unsigned", "signed", "signed hybrid", "signed-hybrid"], default="signed hybrid")
    parser.add_argument("--tom-type", choices=["signed", "unsigned"], default="signed")
    parser.add_argument("--tom-denom", choices=["min", "mean"], default="min")
    parser.add_argument("--min-module-size", type=int, default=50)
    parser.add_argument("--merge-cut-height", type=float, default=0.2)
    parser.add_argument("--sample-cut-height", type=float, default=math.inf)
    parser.add_argument("--deep-split", type=int, choices=range(5), default=2)
    args = parser.parse_args()
    args.network_type = args.network_type.replace("-", " ")
    try:
        args.powers = [int(text) for text in args.powers.split(",")]
    except ValueError as issue:
        raise ValueError("--powers requires comma-separated positive integers.") from issue
    if not args.powers or min(args.powers) < 1 or len(args.powers) != len(set(args.powers)):
        raise ValueError("--powers requires distinct positive integers.")
    if (not math.isfinite(args.tpm_cutoff) or not 0 <= args.r_squared_cut <= 1 or
            not math.isfinite(args.mean_cut) or args.mean_cut < 0 or args.min_module_size < 1 or
            not 0 <= args.merge_cut_height <= 2 or not args.sample_cut_height >= 0):
        raise ValueError("Check finite expression cutoff, R-squared in [0,1], nonnegative mean/sample cut, "
                         "positive module size and merge height in [0,2].")
    return args


def identifier(value):
    return bool(value.strip()) and not any(char in value for char in "\t\r\n\x00")


def read_expression(path):
    import numpy as np
    import pandas as pd
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    samples, values, seen = [], [], set()
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        header = stream.readline().rstrip("\r\n").split("\t")
        if header[0] != "sample" or len(header) < 2:
            raise ValueError("Expected a TSV header beginning with sample, followed by one or more gene IDs.")
        genes = header[1:]
        if len(genes) != len(set(genes)) or not all(identifier(name) for name in genes):
            raise ValueError("Gene IDs must be nonempty and unique (case-sensitive).")
        for line, record in enumerate(stream, 2):
            fields = record.rstrip("\r\n").split("\t")
            if len(fields) != len(header):
                raise ValueError(f"Expression line {line} has {len(fields)} fields, expected {len(header)}.")
            sample = fields[0]
            if not identifier(sample) or sample in seen:
                raise ValueError(f"Duplicate or empty sample ID on line {line}.")
            try:
                row = [float(x) if x.strip().lower() not in ("", "na", "nan") else math.nan for x in fields[1:]]
            except ValueError as issue:
                raise ValueError(f"Nonnumeric expression on line {line}: {issue}") from issue
            if any(math.isinf(x) for x in row):
                raise ValueError(f"Infinite expression on line {line}. Supply finite values or NA.")
            seen.add(sample)
            samples.append(sample)
            values.append(row)
    if not samples:
        raise ValueError("The expression matrix has no sample rows.")
    return pd.DataFrame(np.asarray(values, dtype=float), index=samples, columns=genes)


def write_table(table, name, index=False, index_name=None):
    table.to_csv(name, sep="\t", index=index, index_label=index_name, na_rep="NA", lineterminator="\n")


def export(model, expression, args):
    import numpy as np
    import pandas as pd
    kept_samples = model.datExpr.obs_names.tolist()
    kept_genes = model.datExpr.var_names.tolist()
    if (not kept_samples or not kept_genes or len(set(kept_samples)) != len(kept_samples)
            or len(set(kept_genes)) != len(kept_genes) or not set(kept_samples) <= set(expression.index)
            or not set(kept_genes) <= set(expression.columns)):
        raise ValueError("Original preprocessing returned missing, duplicate or unknown identifiers.")
    labels = model.datExpr.var[["dynamicColors", "moduleColors", "moduleLabels"]].copy()
    labels.columns = ["dynamic_color", "module_color", "module_label"]
    if labels.isna().any().any() or labels.groupby("module_color")["module_label"].nunique().max() != 1:
        raise ValueError("Upstream assignments are incomplete or inconsistent.")
    if labels.groupby("module_label")["module_color"].nunique().max() != 1:
        raise ValueError("An original module label refers to multiple colors.")
    colors = set(labels["module_color"])
    eig = model.MEs
    if (list(eig.index) != kept_samples or not eig.columns.is_unique or not len(eig.columns)
            or set(eig.columns) != {"ME" + color for color in colors if color != "grey"}
            or not np.isfinite(eig.to_numpy(dtype=float)).all()):
        raise ValueError("Original eigengenes have incomplete identifiers, missing values or inconsistent module colors.")
    fits = model.sft
    expected_columns = ["Power", "SFT.R.sq", "slope", "truncated R.sq", "mean(k)", "median(k)", "max(k)"]
    if list(fits.columns) != expected_columns or list(fits["Power"]) != sorted(args.powers) or model.power not in args.powers:
        raise ValueError("Original power fits or chosen power do not match the requested candidates.")
    power_passed = ((fits["SFT.R.sq"] > args.r_squared_cut) & (fits["mean(k)"] <= args.mean_cut)).any()
    write_table(labels, "modules.tsv", True, "gene")
    write_table(eig, "eigengenes.tsv", True, "sample")
    write_table(fits, "soft-threshold.tsv")
    for axis, initial, kept in [("sample", expression.index, kept_samples), ("gene", expression.columns, kept_genes)]:
        selected = set(kept)
        roster = pd.DataFrame({axis: initial.tolist(), "retained": ["true" if name in selected else "false" for name in initial]})
        write_table(roster, axis + "s.tsv")
    warnings = []
    if not power_passed:
        warnings.append(f"No candidate satisfied both power-selection thresholds. PyWGCNA chose power {model.power} "
                        "using its highest-fit rule. Inspect soft-threshold.tsv before interpreting the network.")
    if not np.isfinite(fits.to_numpy(dtype=float)).all():
        warnings.append("PyWGCNA returned non-finite power-fit statistics. Inspect soft-threshold.tsv.")
    if warnings:
        Path("WARNINGS.md").write_text("# PyWGCNA fit warnings\n\n" + "\n\n".join(warnings) + "\n", encoding="utf-8")
    deps = ["PyWGCNA", "numpy", "pandas", "scipy", "scikit-learn", "statsmodels", "matplotlib", "anndata"]
    settings = {"tpm_cutoff": args.tpm_cutoff, "powers": args.powers, "r_squared_cut": args.r_squared_cut,
                "mean_cut": args.mean_cut, "network_type": args.network_type, "tom_type": args.tom_type,
                "tom_denom": args.tom_denom, "min_module_size": args.min_module_size, "merge_cut_height": args.merge_cut_height,
                "sample_cut_height": args.sample_cut_height if math.isfinite(args.sample_cut_height) else "Infinity",
                "deep_split": args.deep_split, "pam_respects_dendro": False}
    runtime = {"package": "PyWGCNA", "version": PIN, "python": platform.python_version(),
               "dependencies": {d: metadata.version(d) for d in deps}, "source_sha256": FILES,
               "parameters": settings, "selected_power": int(model.power), "power_met_thresholds": bool(power_passed),
               "input_samples": len(expression.index), "input_genes": len(expression.columns),
               "retained_samples": len(kept_samples), "retained_genes": len(kept_genes), "module_count": len(eig.columns),
               "grey_genes": int((labels["module_color"] == "grey").sum())}
    Path("runtime.json").write_text(json.dumps(runtime, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def main():
    if sys.version_info < (3, 10):
        raise Prerequisite(f"Python 3.10 or newer is required by NumPy 2.1. {INSTALL}")
    args = arguments()
    upstream = load_package()
    expression = read_expression(args.expression)
    model = upstream.WGCNA(geneExp=expression, TPMcutoff=args.tpm_cutoff, powers=args.powers,
                           RsquaredCut=args.r_squared_cut, MeanCut=args.mean_cut, networkType=args.network_type,
                           TOMType=args.tom_type, minModuleSize=args.min_module_size,
                           MEDissThres=args.merge_cut_height, cut=args.sample_cut_height, save=False)
    try:
        model.preprocess(show=False)
        if args.deep_split == 2 and args.tom_denom == "min":
            model.findModules()
        else:
            model.findModules(kwargs_function={"cutreeHybrid": {"deepSplit": args.deep_split, "pamRespectsDendro": False},
                                               "TOMsimilarity": {"TOMDenom": args.tom_denom}})
        export(model, expression, args)
    except (Exception, SystemExit):
        if model.sft is not None:
            write_table(model.sft, "partial-soft-threshold.tsv")
        raise


if __name__ == "__main__":
    try:
        main()
    except Prerequisite as issue:
        Path("diagnostic.txt").write_text(str(issue), encoding="utf-8")
        print(issue, file=sys.stderr)
        sys.exit(3)
    except (Exception, SystemExit) as issue:
        traceback.print_exc()
        message = f"{type(issue).__name__}: {issue}. Inspect original.log and the expression identifiers, " \
                  "filters and module settings, then retry with a new --out."
        Path("diagnostic.txt").write_text(message, encoding="utf-8")
        sys.exit(2)
