"""Run the installed semopy Model on a numeric observational table."""
import argparse
import csv
import gzip
import json
import logging
import math
import re
import sys
import warnings
from importlib import metadata
from pathlib import Path


class Unavailable(Exception):
    pass


def check_model(text):
    # semopy's separate operation language can evaluate user-supplied symbolic expressions.
    # This input profile accepts regression, measurement and covariance relations only.
    ident = r"[A-Za-z_][A-Za-z_0-9]*"
    number = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
    term = rf"(?:(?:{ident}|{number})\s*\*\s*)?{ident}"
    relation = re.compile(rf"{ident}(?:\s*,\s*{ident})*\s*(?:=~|~~|~)\s*{term}(?:\s*\+\s*{term})*")
    used = False
    for n, raw in enumerate(text.splitlines(), 1):
        line = raw.split("#", 1)[0].strip()
        if not line:
            continue
        if not relation.fullmatch(line):
            raise ValueError(f"Model line {n} requires a ~, =~ or ~~ relation with named variables, labels or fixed numeric coefficients")
        used = True
    if not used:
        raise ValueError("The model file contains no relations")


def read_data(path, names, pd, np):
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader, [])
        if not header or any(not name for name in header) or len(header) != len(set(header)):
            raise ValueError("Supply a TSV with a unique nonempty header for every column")
        missing = sorted(set(names) - set(header))
        if missing:
            raise ValueError("Observed model variables missing from --data: " + ", ".join(missing))
        idx = [header.index(name) for name in names]
        rows = []
        for record in reader:
            if not record:
                continue
            if len(record) != len(header):
                raise ValueError(f"Data line {reader.line_num} has {len(record)} fields; expected {len(header)}")
            row = []
            for column in idx:
                token = record[column].strip()
                if token in {"", "NA", "NaN", "nan", "N/A", "NULL"}:
                    row.append(float("nan"))
                    continue
                try:
                    value = float(token)
                except ValueError as e:
                    raise ValueError(f"Nonnumeric value in column {header[column]} at line {reader.line_num}") from e
                if not math.isfinite(value):
                    raise ValueError(f"Infinite value in column {header[column]} at line {reader.line_num}")
                row.append(value)
            rows.append(row)
    if len(rows) < 2:
        raise Unavailable("Supply at least two observations for this covariance model")
    frame = pd.DataFrame(rows, columns=names, dtype=float)
    if not np.isfinite(frame.to_numpy()).any(axis=0).all():
        raise Unavailable("At least one model variable is completely missing; restore measured data for that variable")
    return frame


class Diagnostics(logging.Handler):
    def __init__(self, notes):
        super().__init__(logging.WARNING)
        self.notes = notes

    def emit(self, record):
        self.notes.append(record.getMessage())


def fit(a, notes):
    try:
        import semopy
        import pandas as pd
        import numpy as np
    except (ImportError, OSError) as e:
        raise Unavailable(f"Install semopy==2.3.11 and its numeric dependencies into the selected Python: {e}") from e
    if semopy.__version__ != "2.3.11":
        raise Unavailable(f"Expected semopy 2.3.11 but loaded {semopy.__version__}. Select --python from the matching environment")
    packages = ["semopy", "numpy", "scipy", "pandas", "sympy", "statsmodels", "scikit-learn", "numdifftools"]
    runtime = {name: metadata.version(name) for name in packages}
    runtime["python"] = sys.version.split()[0]
    (a.out / "runtime.json").write_text(json.dumps(runtime, indent=2) + "\n", encoding="utf-8")
    desc = a.model.read_text(encoding="utf-8-sig")
    check_model(desc)
    model = semopy.Model(desc)
    names = sorted(model.vars["observed"])
    data = read_data(a.data, names, pd, np)
    n_input = len(data)
    missing_cells = int(data.isna().sum().sum())
    incomplete = int(data.isna().any(axis=1).sum())
    if incomplete:
        if a.missing == "error":
            raise ValueError(f"{incomplete} observations have missing model values; choose --missing source or listwise")
        if a.missing == "listwise":
            data = data.dropna()
            if len(data) < 2:
                raise Unavailable("Fewer than two complete observations remain after listwise deletion")
        notes.append(f"Missing values in modeled variables: {missing_cells} cells in {incomplete} input rows. "
                     f"Missing policy {a.missing}; {len(data)} rows passed unchanged to semopy.")
    result = model.fit(data, obj=a.objective, solver=a.solver, options={"maxiter": a.max_iterations})
    fields = dict(objective=result.name_obj, solver=result.name_method, success=bool(result.success),
                  iterations=result.n_it, objective_value=result.fun, message=str(result.message),
                  n_input=n_input, n_fit=len(data), observed_variables=len(names), free_parameters=len(result.x),
                  missing_cells=missing_cells)
    pd.DataFrame([fields]).to_csv(a.out / "fit.tsv", sep="\t", index=False, na_rep="NA")
    if not result.success or not np.isfinite(result.fun) or not np.isfinite(result.x).all():
        raise RuntimeError("Optimizer did not return a converged finite fit: " + str(result.message)
                           + ". Inspect optimizer-attempt.tsv and the original diagnostics")
    info = None if a.information == "none" else a.information
    estimates = model.inspect(information=info, std_est=a.standardized, se_robust=a.robust_se)
    if estimates.empty or not {"lval", "op", "rval", "Estimate"}.issubset(estimates.columns):
        raise RuntimeError("semopy did not return its named parameter table")
    estimates.to_csv(a.out / "estimates.tsv", sep="\t", index=False, na_rep="NA")
    try:
        indices = semopy.calc_stats(model)
    except (ValueError, ZeroDivisionError, ArithmeticError, np.linalg.LinAlgError) as e:
        notes.append(f"Original calc_stats could not produce fit indices: {type(e).__name__}: {e}. "
                     "The fitted estimates are retained. Check model identification and the baseline fit.")
    else:
        indices.to_csv(a.out / "fit-indices.tsv", sep="\t", index=True, index_label="row", na_rep="NA")
        if not np.isfinite(indices.to_numpy(dtype=float)).all():
            notes.append("Original calc_stats returned nonfinite fit indices. Check degrees of freedom and the baseline fit before interpreting them.")
    return 0


def main():
    parser = argparse.ArgumentParser()
    for key in ["model", "data", "out"]:
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--objective", required=True)
    parser.add_argument("--solver", required=True)
    parser.add_argument("--information", required=True)
    parser.add_argument("--missing", required=True)
    parser.add_argument("--standardized", action="store_true")
    parser.add_argument("--robust-se", action="store_true")
    parser.add_argument("--max-iterations", type=int, required=True)
    args = parser.parse_args()
    notes = []
    handler = Diagnostics(notes)
    log = logging.getLogger()
    log.addHandler(handler)
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                return fit(args, notes)
            finally:
                notes.extend(f"{w.category.__name__}: {w.message}" for w in caught)
    except Unavailable as e:
        print(str(e), file=sys.stderr)
        return 3
    except Exception as e:
        print(f"{type(e).__name__}: {e}", file=sys.stderr)
        return 2
    finally:
        log.removeHandler(handler)
        (args.out / "provider-warnings.txt").write_text(
            "".join(" ".join(str(s).splitlines()) + "\n" for s in dict.fromkeys(notes)), encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main())
