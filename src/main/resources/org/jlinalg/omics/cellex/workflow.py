"""OmicsMatic adapter for the released CELLEX 1.2.2 ESObject/compute API."""
import argparse
import csv
import gzip
import hashlib
import io
import inspect
import json
import math
import os
from pathlib import Path
import sys
import tempfile
from importlib import metadata

SOURCE_SHA = "35e7bc9f781b44969bb89cb731a74897c01894eff72b4e835a531975fc1e8577"
METRICS = ("det", "ep", "ges", "nsi")
OUTPUTS = [f"{m}.{k}" for m in METRICS for k in ("esw", "esw_null", "pvals", "esw_s")] + ["esmu", "essd"]


class MissingRuntime(Exception):
    pass


def load_runtime():
    try:
        import cellex
        import numpy as np
        import pandas as pd
        import scipy.io
        import scipy.sparse
        version = metadata.version("cellex")
        if version != "1.2.2":
            raise MissingRuntime(f"Installed CELLEX version is {version}.")
        if "axis" not in inspect.signature(pd.DataFrame.groupby).parameters:
            raise MissingRuntime("The pandas DataFrame.groupby API lacks the axis option required by CELLEX.")
        source = hashlib.sha256()
        root = Path(cellex.__file__).resolve().parent
        for path in sorted(root.rglob("*.py"), key=lambda p: p.relative_to(root).as_posix()):
            name = "cellex/" + path.relative_to(root).as_posix()
            source.update((name + "\t" + hashlib.sha256(path.read_bytes()).hexdigest() + "\n").encode())
        if source.hexdigest() != SOURCE_SHA:
            raise MissingRuntime("The installed CELLEX 1.2.2 Python sources differ from the release.")
        return cellex, np, pd, scipy
    except MissingRuntime:
        raise
    except Exception as exc:  # Only dependency imports and release compatibility checks are in this block.
        raise MissingRuntime(str(exc)) from exc


def parse_bool(value):
    if value not in ("true", "false"):
        raise argparse.ArgumentTypeError("use true or false")
    return value == "true"


def axis(path, header):
    opener = gzip.open if path.suffix == ".gz" else open
    columns = [[] for _ in header]
    with opener(path, "rt", encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        if next(reader, None) != header:
            raise ValueError(f"{path.name} requires header {header}.")
        for line, row in enumerate(reader, 2):
            if len(row) != len(header) or any(not x.strip() or any(ord(c) < 32 for c in x) for x in row):
                raise ValueError(f"Missing field, control character or wrong width in {path.name} line {line}.")
            for target, value in zip(columns, row):
                target.append(value)
    if not columns[0] or len(columns[0]) != len(set(columns[0])):
        raise ValueError(f"Supply a nonempty {header[0]} axis with unique identifiers.")
    return columns


def output_value(x):
    if math.isinf(x):
        return "Inf" if x > 0 else "-Inf"
    return format(x, ".17g")


def write_table(path, table, first_column):
    with path.open("xb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="") as txt:
                table.to_csv(txt, sep="\t", index_label=first_column, na_rep="NaN",
                             float_format=output_value, lineterminator="\n")


def original_summaries(original, np, pd):
    """Yield each input to the original four specificity estimators without running any estimator."""
    for key in ("mean","mean_null","n_nonzero","n_nonzero_null","variance","variance_null"):
        yield key, getattr(original,key), "gene_id"
    for key in ("n_cells_per_anno","n_cells_per_anno_null"):
        yield key, getattr(original,key).to_frame("count"), "cell_type"
    for name, column, values in (("overall_mean","mean",np.mean(original.data.values,axis=1)),
                                 ("overall_nonzero","nonzero",np.count_nonzero(original.data.values,axis=1))):
        yield name, pd.DataFrame({column:values},index=original.data.index), "gene_id"


def specificity(a, output):
    cellex, np, pd, scipy = load_runtime()
    genes, = axis(a.genes, ["gene_id"])
    cells, types = axis(a.cells, ["cell_id", "cell_type"])
    nrow, ncol, nnz, layout, field, symmetry = scipy.io.mminfo(str(a.counts))
    if (nrow, ncol) != (len(genes), len(cells)):
        raise ValueError("Matrix shape and gene/cell axis lengths differ; rows are genes and columns are cells.")
    if (layout, symmetry) != ("coordinate", "general") or field not in ("integer", "real"):
        raise ValueError("Supply a general coordinate Matrix Market gene-by-cell matrix with integer or real counts.")
    if len(set(types)) < 2:
        raise ValueError("Supply at least two distinct cell types to compare.")
    if "gene_id" in types:
        raise ValueError("Use a cell type label distinct from the output axis header gene_id.")
    counts = scipy.io.mmread(str(a.counts))
    if not scipy.sparse.issparse(counts):
        raise ValueError("Expected a sparse coordinate Matrix Market file.")
    if counts.data.size and (not np.isfinite(counts.data.max()) or not counts.data.min() >= 0):
        raise ValueError("Supply finite, nonnegative counts in every coordinate.")
    # Fortran order matches the original tabular CSV importer. COO duplicates are summed.
    dense = counts.astype(a.dtype, copy=False).toarray(order="F")
    del counts
    if not np.isfinite(dense.max()):
        raise ValueError("Summed counts exceed the selected dtype; check values or use float64.")
    data = pd.DataFrame(dense, index=genes, columns=cells, copy=False)
    labels = pd.Series(types, index=cells, dtype=object)
    model = cellex.ESObject(data, annotation=labels, dtype=a.dtype, normalize=a.normalize,
                            remove_non_expressed=a.remove_non_expressed, anova=a.anova)
    del data, dense
    observed = model.summary_data.mean
    if observed.empty:
        raise ValueError("No genes survived the selected CELLEX filters. Check counts, annotations and filters.")
    if a.summaries_only:
        tables = original_summaries(model.summary_data, np, pd)
    else:
        model.compute()
        if set(model.results) != set(OUTPUTS):
            raise ValueError("Original compute() did not return the 18 expected CELLEX 1.2.2 result tables.")
        tables = ((name, model.results[name], "gene_id") for name in OUTPUTS)
    counts_per_key = {}
    for name, table, first_column in tables:
        if not a.summaries_only and (not table.index.equals(observed.index) or not table.columns.equals(observed.columns)):
            raise ValueError(f"Original axes differ across returned tables at {name}.")
        bad = int((~np.isfinite(table.to_numpy())).sum())
        if bad:
            counts_per_key[name] = bad
        write_table(output / (name + ".tsv.gz"), table, first_column)
    if counts_per_key:
        print("WARNING Original CELLEX returned nonfinite values. Inspect run.json by result and check retained "
              "gene counts, cell type sizes, variance and nominal significance before interpretation.", file=sys.stderr)
    record = {"version": "1.2.2", "source_sha256": SOURCE_SHA, "dtype": a.dtype, "normalize": a.normalize,
              "mode": "summaries" if a.summaries_only else "specificity",
              "anova": a.anova, "remove_non_expressed": a.remove_non_expressed, "input_genes": nrow,
              "input_cells": ncol, "input_coordinates": nnz, "retained_genes": len(observed.index),
              "cell_types": len(observed.columns), "nonfinite_cells_by_table": counts_per_key,
              "dependencies": {k: metadata.version(k) for k in ("cellex","numpy","scipy","pandas","h5py")}}
    (output / "run.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for param in ("counts","genes","cells","out"):
        parser.add_argument("--" + param, required=True, type=Path)
    parser.add_argument("--dtype", choices=["float32","float64"], default="float32")
    parser.add_argument("--summaries-only", type=parse_bool, default=False)
    for param in ("normalize","remove-non-expressed","anova"):
        parser.add_argument("--" + param, type=parse_bool, default=True)
    a = parser.parse_args()
    try:
        if a.out.exists() and (not a.out.is_dir() or any(a.out.iterdir())):
            raise ValueError("Supply a new or empty result directory.")
        for path in (a.counts, a.genes, a.cells):
            if not path.is_file() or not os.access(path, os.R_OK):
                raise FileNotFoundError(f"Missing or unreadable {path}.")
        with tempfile.TemporaryDirectory(dir=a.out.parent) as temp:
            stage = Path(temp)
            specificity(a, stage)
            if a.out.exists():
                if not a.out.is_dir() or any(a.out.iterdir()):
                    raise ValueError("The result directory changed while CELLEX was running.")
                a.out.rmdir()  # Windows requires an absent destination for a directory rename.
            stage.rename(a.out)
        return 0
    except MissingRuntime as exc:
        print(f"SKIP3 Select a Python installation of original CELLEX 1.2.2 with compatible dependencies "
              f"(tested NumPy 1.23.5, SciPy 1.10.1, pandas 1.5.3): {exc}", file=sys.stderr)
        return 3
    except (PermissionError, FileNotFoundError, MemoryError) as exc:
        print(f"SKIP3 Provide readable inputs and a writable output parent with enough memory for a dense "
              f"{a.dtype} gene-by-cell matrix and upstream working copies: {exc}", file=sys.stderr)
        return 3
    except Exception as exc:
        print(f"FAIL2 CELLEX specificity failed. Check matrix dimensions, nonnegative counts, annotations, "
              f"cell type sizes and selected expression filters. {type(exc).__name__}: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
