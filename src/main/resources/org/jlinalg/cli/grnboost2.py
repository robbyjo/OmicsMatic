"""Run the released Arboreto GRNBoost2 algorithm on a supplied expression matrix."""
import argparse
import csv
import gzip
import json
import logging
import os
import platform
import sys
import tempfile
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path


class MissingRuntime(Exception):
    """The selected environment cannot execute the qualified source."""


def open_text(path):
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    return opener(path, "rt", encoding="utf-8-sig", newline="")


def check_labels(labels, kind):
    if not labels or any(not value.strip() or any(ord(c) < 32 or ord(c) == 127 for c in value)
                         for value in labels):
        raise ValueError(f"Supply nonempty {kind} labels without control characters.")
    if len(set(labels)) != len(labels):
        raise ValueError(f"Duplicate {kind} labels. Supply one unambiguous identifier per entry.")


def read_labels(path, kind):
    with open_text(path) as stream:
        labels = [line.rstrip("\r\n") for line in stream]
    check_labels(labels, kind)
    return labels


def read_expression(args, np, pd):
    if args.matrix_genes:
        if args.cell_id_column is not None:
            raise ValueError("--cell-id-column applies only to a TSV expression matrix.")
        from scipy.io import mmread
        from scipy.sparse import csc_matrix, issparse
        genes = read_labels(args.matrix_genes, "gene")
        with (gzip.open if args.expression.suffix.lower() == ".gz" else open)(args.expression, "rb") as stream:
            source = mmread(stream)
        if source.shape[0] != len(genes):
            raise ValueError("Matrix Market rows must correspond to the ordered --matrix-genes file.")
        if np.iscomplexobj(source.data if issparse(source) else source):
            raise ValueError("Expression must be real-valued.")
        values = csc_matrix(source.T, dtype=np.float64)
        if not np.isfinite(values.data).all():
            raise ValueError("Expression contains a nonfinite value. Supply a finite matrix.")
        return values, genes

    with open_text(args.expression) as stream:
        columns = next(csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE), [])
    check_labels(columns, "column")
    id_column = args.cell_id_column
    if id_column is not None and columns[0] != id_column:
        raise ValueError(f"The first expression column must be the declared cell ID column {id_column!r}.")
    genes = columns if id_column is None else columns[1:]
    if not genes:
        raise ValueError("The expression matrix has no gene columns.")
    types = dict.fromkeys(genes, np.float64)
    if id_column is not None:
        types[id_column] = str
    table = pd.read_csv(args.expression, sep="\t", header=0, dtype=types, encoding="utf-8-sig",
                        quoting=csv.QUOTE_NONE, skip_blank_lines=False, keep_default_na=False,
                        float_precision="round_trip")
    if not isinstance(table.index, pd.RangeIndex) or table.columns.tolist() != columns:
        raise ValueError("Rows must contain exactly the columns named in the TSV header.")
    if id_column is not None:
        check_labels(table.pop(id_column).tolist(), "cell")
    values = table.to_numpy(copy=False)
    if not np.isfinite(values).all():
        raise ValueError("Expression contains a nonfinite value. Supply a finite matrix.")
    return values, genes


class FitLog(logging.Handler):
    """Dask workers share the process, so exhausted upstream retries are visible."""
    def __init__(self, single_tf):
        super().__init__(logging.WARNING)
        self.single_tf = single_tf
        self.exhausted = []
        self.retries = 0
        self.self_only = False

    def emit(self, record):
        message = record.getMessage()
        if "Retry (" not in message:
            return
        self.retries += 1
        if "Retry (10/10)" in message:
            if self.single_tf and f"Cleaned TF matrix is empty, skipping inference of target {self.single_tf}." in message:
                self.self_only = True
            else:
                self.exhausted.append(message)


def dependencies():
    # Arboreto 0.1.6 builds an empty metadata collection with the legacy Dask dataframe API.
    os.environ["DASK_DATAFRAME__QUERY_PLANNING"] = "False"
    names = ("arboreto", "dask", "distributed", "scikit-learn", "numpy", "scipy", "pandas")
    try:
        editions = {name: version(name) for name in names}
        if editions["arboreto"] != "0.1.6":
            raise MissingRuntime(f"Selected Arboreto {editions['arboreto']}. Install the qualified version 0.1.6.")
        import numpy as np
        import pandas as pd
        from distributed import Client, LocalCluster
        from arboreto.algo import grnboost2
    except (PackageNotFoundError, ImportError, AttributeError, OSError, ValueError) as error:
        raise MissingRuntime(f"Cannot load the GRNBoost2 dependencies: {error}") from error
    return editions, np, pd, Client, LocalCluster, grnboost2


def infer(args):
    editions, np, pd, client_type, cluster_type, grnboost2 = dependencies()
    expression, genes = read_expression(args, np, pd)
    if expression.shape[0] < 2 or not genes:
        raise ValueError("Supply at least two observations and one gene.")
    requested = read_labels(args.tf_names, "transcription factor") if args.tf_names else genes
    universe = set(genes)
    matched = [gene for gene in requested if gene in universe]
    if not matched:
        raise ValueError("No transcription factors match the expression gene names. Check identifier type and case.")
    notes = []
    if len(matched) != len(requested):
        notes.append(f"{len(requested) - len(matched)} supplied TF identifiers are absent from the matrix. "
                     "Only the exact matches were used. Check gene identifiers and case.")
    handler = FitLog(matched[0] if len(matched) == 1 else None)
    logger = logging.getLogger("arboreto.core")
    logger.addHandler(handler)
    try:
        with tempfile.TemporaryDirectory(dir=args.out) as scratch:
            with cluster_type(n_workers=args.workers, threads_per_worker=1, processes=False,
                              dashboard_address=None, local_directory=scratch) as cluster, client_type(cluster) as client:
                client.wait_for_workers(args.workers)
                links = grnboost2(expression_data=expression, gene_names=genes, tf_names=matched,
                                  client_or_address=client, early_stop_window_length=args.early_stop_window,
                                  limit=args.limit, seed=args.seed)
    except (ValueError, TypeError) as error:
        if "at least one delayed" in str(error).lower():
            raise MissingRuntime("Dask rejected Arboreto 0.1.6's empty metadata graph. "
                                 "Use the compatible Dask/distributed versions in the installation guide.") from error
        raise
    finally:
        logger.removeHandler(handler)
    if handler.exhausted:
        raise RuntimeError(f"Arboreto exhausted retries for {len(handler.exhausted)} target(s). "
                           f"First failure: {handler.exhausted[0]}")
    if handler.self_only:
        notes.append(f"The sole regulator {matched[0]} has no predictor for its own target model. "
                     "Arboreto excluded that self-link.")
    if handler.retries and not (handler.self_only and handler.retries == 10):
        notes.append(f"Arboreto logged {handler.retries} fit retries. Inspect the worker log.")
    if links.columns.tolist() != ["TF", "target", "importance"]:
        raise ValueError("Unexpected Arboreto output schema.")
    scores = links["importance"]
    if (not np.isfinite(scores).all() or not (scores > 0).all() or not scores.is_monotonic_decreasing
            or not links["TF"].isin(matched).all() or not links["target"].isin(genes).all()
            or (links["TF"] == links["target"]).any() or links.duplicated(["TF", "target"]).any()):
        raise ValueError("Arboreto returned invalid or incorrectly ordered adjacencies. Inspect the runtime.")
    if links.empty:
        notes.append("Arboreto returned zero positive-weight links. Check expression variation and TF overlap.")
    links.to_csv(args.out / "adjacencies.tsv", sep="\t", index=False, quoting=csv.QUOTE_NONE, lineterminator="\n")
    metadata = dict(algorithm="arboreto.algo.grnboost2", packages=editions, python=platform.python_version(),
                    input_format="matrix-market-genes-by-cells" if args.matrix_genes else "tsv-cells-by-genes",
                    observations=expression.shape[0], genes=len(genes), requested_tfs=len(requested),
                    matched_tfs=len(matched), seed=args.seed, limit=args.limit, workers=args.workers,
                    early_stop_window=args.early_stop_window, edge_count=len(links), warnings=notes)
    (args.out / "runtime.json").write_text(json.dumps(metadata, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--expression", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--tf-names", type=Path)
    parser.add_argument("--matrix-genes", type=Path)
    parser.add_argument("--cell-id-column")
    parser.add_argument("--seed", type=int)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--early-stop-window", type=int, default=25)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    if args.seed is not None and not 0 <= args.seed <= 0xffffffff:
        parser.error("Use a uint32 seed.")
    if args.workers < 1 or args.early_stop_window < 1 or (args.limit is not None and args.limit < 1):
        parser.error("Use strictly positive workers, early-stop window and link limit.")
    try:
        infer(args)
    except MissingRuntime as error:
        print(f"SKIPPED: {error} Install the packages in docs/grnboost2.md and select that Python with --python.", file=sys.stderr)
        return 3
    except Exception as error:
        print(f"FAILED: {type(error).__name__}: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
