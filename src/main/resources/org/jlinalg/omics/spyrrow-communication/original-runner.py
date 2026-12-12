# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Execute the pinned Spyrrow 0.1 communication function using a private input exchange."""
import csv
import hashlib
import os
import pickle
import sys
import types
from pathlib import Path


PINS = {
    "basic": "efdf7d2d4c76297c72cbdb478375953a6ddb6f25d383698c03362f2f75525a26",
    "cn": "e4ec423654e357fa1d1879c52c048799480c47b6d07c3c35403a8ec23df6868b",
}


def source_module(name):
    path = Path(name + ".py")
    source = path.read_bytes()
    if hashlib.sha256(source).hexdigest() != PINS[name]:
        raise ValueError("Bundled Spyrrow " + name + ".py has an unexpected digest. Rebuild from the pinned resources.")
    module = types.ModuleType("spyrrow.commu." + name)
    module.__file__ = str(path.resolve())
    module.__package__ = "spyrrow.commu"
    sys.modules[module.__name__] = module
    return module, compile(source, module.__file__, "exec")


def load_original():
    # The original relative import needs a package namespace. Other Spyrrow modules
    # import graphics and neural-network packages unused by this communication function.
    for name in ("spyrrow", "spyrrow.commu"):
        package = types.ModuleType(name)
        package.__path__ = []
        sys.modules[name] = package
    basic, code = source_module("basic")
    exec(code, basic.__dict__)
    cn, code = source_module("cn")
    try:
        exec(code, cn.__dict__)
    except NameError as failure:
        if str(failure) != "name 'nam' is not defined" or "call" not in cn.__dict__:
            raise
        print("WARNING The complete original cn.py defines call and then fails in its appended "
              "study-specific script because 'nam' is undefined. Running the function object "
              "defined before that failure. An ordinary import of the communication module fails.", file=sys.stderr)
        return cn.call
    raise RuntimeError("The pinned module did not produce its documented post-definition diagnostic.")


def rows(path):
    with Path(path).open(encoding="utf-8", newline=None) as handle:
        return [line.rstrip("\n").split("\t") for line in handle]


def main():
    if sys.implementation.name != "cpython" or sys.version_info < (3, 8):
        print("SKIPPED Supply CPython 3.10.5 with numpy, pandas, scipy, opencv-python-headless, "
              "matplotlib, shapely and networkx, or use the native engine.", file=sys.stderr)
        return 3
    if os.environ.get("PYTHONHASHSEED") != "0" or sys.flags.ignore_environment:
        raise ValueError("Run using the adapter with PYTHONHASHSEED=0 to preserve a reproducible set order.")
    print("Original interpreter: CPython " + sys.version.split()[0] + ", " + sys.hash_info.algorithm
          + ", PYTHONHASHSEED=0.", file=sys.stderr)
    if sys.version_info[:3] != (3, 10, 5):
        print("WARNING The paper reports CPython 3.10.5. On this version, set-derived aggregate column "
              "order may differ. Compare by full column name.", file=sys.stderr)
    try:
        import numpy as np
        import pandas as pd
        call = load_original()
    except (ImportError, OSError) as error:
        print("SKIPPED A scientific runtime dependency could not load: " + str(error)
              + ". Install numpy, pandas, scipy, opencv-python-headless, matplotlib, shapely and "
              "networkx in the selected interpreter, or use the native engine.", file=sys.stderr)
        return 3

    genes = [row[0] for row in rows("genes.txt")]
    axes = rows("cells.tsv")
    cells = [row[0] for row in axes]
    expression = np.fromfile("expression.f64", dtype=">f8").astype(np.float64, copy=False)
    matrix = pd.DataFrame(expression.reshape(len(cells), len(genes)), index=cells, columns=genes)
    coords = pd.DataFrame([(float(x), float(y)) for _, x, y in axes], index=cells, columns=["x", "y"])
    pairs = rows("pairs.tsv")
    available = set(genes)
    usable = [(ligand, receptor) for ligand, receptor in pairs if ligand in available and receptor in available]
    if len(available) < len(genes):
        print("WARNING Duplicate gene headers use their first source column.", file=sys.stderr)
    if len(usable) < len(pairs):
        print("WARNING " + str(len(pairs) - len(usable)) + " database rows lack at least one gene "
              "in the expression matrix.", file=sys.stderr)
    if len(set(usable)) < len(usable):
        print("WARNING Repeated mapped ligand–receptor rows collapse to one source interaction.",
              file=sys.stderr)
    if not usable:
        print("WARNING No database interactions have both genes in the expression matrix. "
              "The original output contains only the cell-pair identifiers.", file=sys.stderr)
    # cn.call loads a fixed relative path; create the pickle locally from validated strings.
    database = Path("database")
    database.mkdir()
    with (database / "explicit.pickle").open("xb") as handle:
        pickle.dump(([row[0] for row in pairs], [row[1] for row in pairs]), handle, protocol=4)
    adata = types.SimpleNamespace(X=matrix, obs=coords)
    try:
        scores = call(adata, connect_dist=float(sys.argv[1]), database="explicit")
    except IndexError as error:
        print("ERROR Original cn.call: " + str(error) + ". Check that at least one cell pair has a "
              "distance strictly below the threshold in your chosen coordinate units.", file=sys.stderr)
        return 2
    except ValueError as error:
        print("ERROR Original cn.call: " + str(error) + ". For a math domain error, inspect the "
              "signed expression values in each mapped ligand–receptor product.", file=sys.stderr)
        return 2
    for column in scores:
        if not np.isfinite(scores[column].to_numpy()).all():
            print("WARNING Nonfinite scores were retained. Inspect the corresponding input expression "
                  "and products.", file=sys.stderr)
            break
    scores.index.name = "cell_pair"
    scores.to_csv(sys.argv[2], sep="\t", encoding="utf-8", na_rep="NaN", quoting=csv.QUOTE_NONE, quotechar=None, lineterminator="\n")
    print("Original scores: " + str(scores.shape[0]) + " cell pairs, " + str(scores.shape[1])
          + " columns.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
