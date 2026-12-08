"""Prepare independent published measurements for historical seaborn benchmarking."""
import csv
import hashlib
import pathlib
import sys
import numpy as np
import pandas as pd

root = pathlib.Path(sys.argv[1])
dest = root / "data"
dest.mkdir(exist_ok=True)
p = pd.read_csv(root / "refs/penguins.csv", dtype=str, keep_default_na=False)
assert len(p) == 344
p.to_csv(dest / "penguins.tsv", sep="\t", index=False)
raw = pd.read_csv(root / "refs/pasilla_gene_counts.tsv", sep="\t", index_col=0)
cpm = np.log2(1 + 1e6 * raw / raw.sum(axis=0))
selected = cpm.loc[raw.min(axis=1) >= 30].iloc[:35]
assert selected.shape == (35, 7)
selected.to_csv(dest / "pasilla-matrix.tsv", sep="\t", index_label="gene", float_format="%.17g")
q = np.linspace(0.01, 0.99, 99)
axes = pd.DataFrame({"probability": q, "untreated": cpm["untreated1"].quantile(q).to_numpy(),
                     "treated": cpm["treated1"].quantile(q).to_numpy()})
axes.to_csv(dest / "pasilla-quantiles.tsv", sep="\t", index=False, float_format="%.17g")
print("Pasilla:", raw.shape, list(raw.columns), "selected", selected.shape)
