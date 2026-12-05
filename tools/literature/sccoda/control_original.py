"""Prepare two original scCODA benchmark datasets and run independent original HMC fits.

The release's HDF5 uses an outer join; apply its own all-NaN variable removal for each dataset.
Cases use original generated integer counts. The second case adds a defined two-level batch
to exercise a factorial design; its batch effects are software controls.
"""
import argparse
import csv
import hashlib
import io
import json
import os
import random
import zipfile
from pathlib import Path

os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", TF_NUM_INTRAOP_THREADS="1",
                  TF_NUM_INTEROP_THREADS="1", CUDA_VISIBLE_DEVICES="-1", TF_ENABLE_ONEDNN_OPTS="0", TF_CPP_MIN_LOG_LEVEL="2")
ARCHIVE_SHA = "e2d5967d36215770b5647386aeaabb2eca740dff47a2d63253906fe8e099e3eb"
SIM = "sccoda_benchmark_data/model_comparison/"
CASES = {"published": {"seed": 54, "samples": 20000, "burnin": 5000, "leapfrog": 10, "fdr": 0.05},
         "factorial": {"seed": 71, "samples": 1200, "burnin": 300, "leapfrog": 7, "fdr": 0.2},
         "fixed-step": {"seed": 54, "samples": 2500, "burnin": 500, "leapfrog": 10, "fdr": 0.05,
                        "step_size": .002, "adapt_steps": 0}}


def source(path, case):
    import h5py
    import numpy as np
    import pandas as pd
    with path.open("rb") as f:
        if hashlib.sha256(f.read()).hexdigest() != ARCHIVE_SHA:
            raise ValueError("Unexpected public benchmark digest")
    with zipfile.ZipFile(path) as archive:
        released_effects = pd.read_csv(archive.open(SIM + "sccoda_effects"))
        with h5py.File(io.BytesIO(archive.read(SIM + "generated_data")), "r") as h:
            dataset = h["obs/dataset_no"][:]
            categories = h["obs/__categories/dataset_no"][:]
            if not np.array_equal(categories, np.arange(len(categories))):
                raise ValueError("Changed original dataset indices")
            selected = 0
            if case == "factorial":
                selected = int(next(g for g, n in enumerate(np.bincount(dataset)) if n >= 8))
            keep = dataset == selected
            values = h["X"][keep]
            cols = ~np.isnan(values).all(axis=0)
            y = values[:, cols]
            if not np.isfinite(y).all() or (y != np.floor(y)).any():
                raise ValueError("Invalid reference count block")
            names = h["var/_index"][:].astype(str)[cols]
            ids = pd.Index(h["obs/_index"][:].astype(str)[keep], name="sample_id")
            exposure = h["obs/x_0"][:][keep]
    counts = pd.DataFrame(y.astype(int), columns=names, index=ids)
    cov = pd.DataFrame({"x_0": exposure.astype(int)}, index=ids)
    ref, formula = "4", "x_0"
    if case == "factorial":
        if min(np.bincount(exposure.astype(int))) < 2:
            raise ValueError("Factorial test requires both original exposure groups in duplicate")
        cov["Condition"] = np.where(exposure == 0, "Control", "Case")
        cov["Batch"] = cov.groupby("Condition").cumcount().map(lambda k: "one" if k % 2 == 0 else "two")
        ref, formula = "automatic", "Condition * Batch"
    return counts, cov, ref, formula, selected, released_effects


def run_original(archive, case, out):
    import anndata as ad
    import numpy as np
    import pandas as pd
    import tensorflow as tf
    from sccoda.util.comp_ana import CompositionalAnalysis
    counts, cov, ref, formula, group_id, published = source(archive, case)
    out.mkdir()
    counts.to_csv(out / "counts.tsv", sep="\t")
    # Deliberately shuffle metadata for the wrapper. The independent direct model is already aligned.
    cov.iloc[::-1].to_csv(out / "covariates.tsv", sep="\t")
    if case == "factorial":
        cov["Condition"] = pd.Categorical(cov.Condition, categories=["Control", "Case"])
        cov["Batch"] = pd.Categorical(cov.Batch, categories=["one", "two"])
    meta = CASES[case]
    data = ad.AnnData(X=counts.to_numpy(dtype=float), obs=cov, var=pd.DataFrame(index=counts.columns), dtype=float)
    random.seed(meta["seed"])
    np.random.seed(meta["seed"])
    tf.random.set_seed(meta["seed"])
    model = CompositionalAnalysis(data, formula=formula, reference_cell_type=ref)
    result = model.sample_hmc(num_results=meta["samples"], num_burnin=meta["burnin"],
                              num_leapfrog_steps=meta["leapfrog"], step_size=meta.get("step_size", .01),
                              num_adapt_steps=meta.get("adapt_steps"), verbose=False)
    result.set_fdr(meta["fdr"])
    result.to_netcdf(str(out / "original.nc"), compress=False)
    for name, frame in [("effects", result.effect_df), ("intercepts", result.intercept_df)]:
        frame.to_csv(out / (name + ".tsv"), sep="\t", float_format="%.17g", na_rep="NaN", lineterminator="\n")
    record = {"dataset_no": group_id, "counts_shape": list(counts.shape), "formula": formula,
              "reference_request": ref, "reference": str(counts.columns[model.reference_cell_type]),
              "threshold": float(result.model_specs["threshold_prob"]), "seed": meta["seed"],
              "original_names": list(result.posterior.data_vars)}
    if case == "published":
        # Original reproducibility release indexes dataset zero first, with reference cell index 4.
        original = published.iloc[:5]
        refit = result.effect_df.reset_index()
        if list(original["Cell Type"].astype(str)) != list(refit["Cell Type"].astype(str)):
            raise ValueError("Published and refit axes differ")
        p, q = original["Final Parameter"].values, refit["Final Parameter"].values
        record["released_comparison"] = {"effects": len(q), "same_nonzero_decisions": int(np.sum((p != 0) == (q != 0))),
                "same_signed_decisions": int(np.sum(np.sign(p) == np.sign(q))),
                "reported_nonzero_effects": int(np.count_nonzero(p)), "refit_nonzero_effects": int(np.count_nonzero(q)),
                "max_abs_final_parameter_difference": float(np.max(abs(p-q))),
                "max_abs_inclusion_probability_difference": float(np.max(abs(original["Inclusion probability"].values -
                                                                            refit["Inclusion probability"].values))),
                "scope": "Original published stochastic fit compared with this specified seed and scCODA 0.1.9."}
    (out / "reference.json").write_text(json.dumps(record, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("case", choices=CASES)
    p.add_argument("new_directory", type=Path)
    p.add_argument("--retained-control", choices=(1, 2, 3), type=int,
                   help="Exercise the original short-chain behavior with three burn-in and one leapfrog step")
    args = p.parse_args()
    if args.retained_control is not None:
        CASES[args.case].update(samples=3 + args.retained_control, burnin=3, leapfrog=1)
    run_original(args.archive, args.case, args.new_directory)
