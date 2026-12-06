"""Measure full-cohort TMM sensitivity and export original pyQTL factors for a separate R rank check."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from qtl import io, norm


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ["counts", "independent-r", "factors", "out"]:
        p.add_argument("--" + name, type=Path, required=True)
    a = p.parse_args()
    counts = io.read_gct(str(a.counts), load_description=False)
    original = norm.edger_calcnormfactors(counts)
    r = pd.read_csv(a.independent_r / "library-factors.tsv", sep="\t", index_col=0)
    assert r.index.tolist() == counts.columns.tolist()
    diff = np.abs(original - r["norm.factors"].to_numpy())
    with a.factors.open("x") as f:
        pd.DataFrame({"factor": original}, index=counts.columns).to_csv(f, sep="\t", float_format="%.17g")
    with a.out.open("x") as f:
        json.dump(dict(compared_samples=len(diff), max_absolute_library_size_difference=float(
                      np.max(np.abs(counts.sum().to_numpy() - r["lib.size"].to_numpy()))),
                       max_absolute_factor_difference=float(np.max(diff)),
                       median_absolute_factor_difference=float(np.median(diff)),
                       factors_differing_over_1e_minus_10=int(np.sum(diff > 1e-10))), f, indent=2)
        f.write("\n")
