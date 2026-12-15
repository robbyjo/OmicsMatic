# SPDX-License-Identifier: GPL-3.0-or-later
"""Call the installed original decoupler 1.5.0 activity methods on labelled tables."""
import argparse
import csv
import gzip
import json
import platform
import sys
import warnings
from importlib import metadata
from pathlib import Path


def table(path, pd):
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", strict=True)
        header = next(reader, [])
        if len(header) < 2 or any(not s for s in header[1:]) or len(set(header)) != len(header):
            raise ValueError("Expected a TSV header with at least two nonduplicated columns")
        rows = []
        for number, row in enumerate(reader, 2):
            if len(row) != len(header):
                raise ValueError(f"Expected {len(header)} TSV fields on row {number}")
            rows.append(row)
        if not rows:
            raise ValueError("Input TSV has no data rows")
        return pd.DataFrame(rows, columns=header)


def run(args, dc, pd, np):
    frame = table(args.matrix, pd)
    ids = frame.iloc[:, 0]
    if ids.eq("").any() or ids.duplicated().any():
        raise ValueError("Matrix observation IDs must be nonempty and unique")
    matrix = frame.iloc[:, 1:].apply(pd.to_numeric, errors="raise")
    matrix.index = pd.Index(ids.to_numpy(), name="observation")
    network = table(args.network, pd)
    columns = [args.source_col, args.target_col, args.weight_col]
    if len(set(columns)) != 3 or any(c not in network.columns for c in columns):
        raise ValueError("Supply distinct source, target and weight column names from the network header")
    if network[[args.source_col, args.target_col]].eq("").to_numpy().any():
        raise ValueError("Network source and target IDs must be nonempty")
    network[args.weight_col] = pd.to_numeric(network[args.weight_col], errors="raise")
    if not np.isfinite(network[args.weight_col]).all():
        raise ValueError("Network weights must be finite")
    method = {"ulm": dc.run_ulm, "mlm": dc.run_mlm}[args.operation]
    with warnings.catch_warnings(record=True) as notes:
        warnings.simplefilter("always")
        estimate, pvalue = method(matrix, network, source=args.source_col, target=args.target_col,
                                  weight=args.weight_col, min_n=args.min_n, batch_size=args.batch_size,
                                  use_raw=False)
    if not estimate.index.equals(pvalue.index) or not estimate.columns.equals(pvalue.columns) or estimate.empty:
        raise ValueError("Original decoupler returned empty or unaligned estimate and p-value matrices")
    for output, name in [(estimate, "estimates.tsv"), (pvalue, "pvalues.tsv")]:
        output.to_csv(name, sep="\t", index_label="observation", na_rep="NA", float_format="%.17g")
    undefined = int((~np.isfinite(estimate.values) | ~np.isfinite(pvalue.values)).sum())
    dropped = len(matrix) - len(estimate)
    diagnostics = sorted({str(n.message) for n in notes})
    if undefined:
        diagnostics.append(f"{undefined} observation/source results are nonfinite. Inspect constant profiles, source weights and remaining degrees of freedom.")
    if dropped:
        diagnostics.append(f"Original preprocessing omitted {dropped} all-zero observations.")
    versions = {name:metadata.version(name) for name in ("decoupler","numpy","scipy","pandas","numba","anndata")}
    info = {"operation":args.operation,"versions":versions,"python":platform.python_version(),
            "input_observations":len(matrix),"input_features":matrix.shape[1],"input_edges":len(network),
            "output_observations":estimate.shape[0],"output_sources":estimate.shape[1],
            "nonfinite_estimate_or_pvalue":undefined,"min_n":args.min_n,"batch_size":args.batch_size,"warnings":diagnostics}
    Path("runtime.json").write_text(json.dumps(info,indent=2)+"\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation",choices=["ulm","mlm"])
    parser.add_argument("matrix")
    parser.add_argument("network")
    parser.add_argument("--source-col",default="source")
    parser.add_argument("--target-col",default="target")
    parser.add_argument("--weight-col",default="weight")
    parser.add_argument("--min-n",type=int,default=5)
    parser.add_argument("--batch-size",type=int,default=10000)
    args = parser.parse_args()
    try:
        version = metadata.version("decoupler")
        if version != "1.5.0":
            raise ImportError(f"found decoupler {version}")
        import decoupler as dc
        import pandas as pd
        import numpy as np
    except Exception as error:
        detail = " ".join(str(error).split())
        print(f"Install decoupler==1.5.0 in a compatible Python environment and select it with --python. {detail}", file=sys.stderr)
        return 3
    try:
        run(args, dc, pd, np)
    except Exception as error:
        detail = " ".join(str(error).split())
        print(f"Original decoupler {args.operation} analysis failed: {type(error).__name__}: {detail}",file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
