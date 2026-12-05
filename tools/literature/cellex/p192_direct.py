"""Run unchanged upstream CELLEX 1.2.2 directly against the four original GEO files for one P192 cohort."""
import argparse
from importlib.metadata import version
from pathlib import Path

import cellex
import numpy as np
import pandas as pd
from scipy.io import mmread

from p192_sources import COHORTS


def analyze(originals, cohort, out, order):
    if version("cellex") != "1.2.2":
        raise RuntimeError("Use the pinned original CELLEX 1.2.2 environment")
    out.mkdir()
    series = COHORTS[cohort]
    def read(stem, **kwargs):
        return pd.read_csv(originals / f"{series}_{stem}.tsv.gz", sep="\t", dtype=str, keep_default_na=False, **kwargs)
    genes = read("features", header=None).iloc[:, 0]
    cells = read("barcodes", header=None).iloc[:, 0]
    meta = read("meta_data", index_col=0)
    if not meta.index.is_unique or not cells.is_unique or not genes.is_unique or set(meta.index) != set(cells):
        raise ValueError("GEO identifiers are duplicated or fail the exact expression-to-metadata join")
    counts = mmread(str(originals / f"{series}_matrix.mtx.gz"))
    if counts.shape != (len(genes), len(cells)) or np.any(counts.data < 0):
        raise ValueError("Invalid public counts")
    data = pd.DataFrame(counts.astype(np.float32).toarray(order=order), index=genes.to_numpy(), columns=cells.to_numpy())
    del counts
    model = cellex.ESObject(data=data, annotation=meta["CellType"], verbose=True)
    del data
    model.compute(verbose=True)
    if len(model.results) != 18:
        raise RuntimeError("Upstream default result set incomplete")
    for key, frame in model.results.items():
        frame.to_csv(out / f"{key}.tsv.gz", sep="\t", index_label="gene_id", na_rep="NaN", float_format="%.17g")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("originals", type=Path)
    p.add_argument("cohort", choices=COHORTS)
    p.add_argument("new_directory", type=Path)
    p.add_argument("--order", choices=("F", "C"), default="F",
                   help="F matches the upstream column-oriented text import; C tests memory-layout sensitivity")
    a = p.parse_args()
    analyze(a.originals, a.cohort, a.new_directory, a.order)
