"""Compare normal scCODA fit outputs with independent direct HMC arrays and full tables."""
import argparse
import hashlib
import json
import zipfile
from pathlib import Path

import arviz as az
import numpy as np
import pandas as pd
from sccoda.util.result_classes import CAResult


def digest(path):
    with path.open("rb") as s:
        return hashlib.sha256(s.read()).hexdigest()


def numeric(left, right):
    if left.shape != right.shape:
        raise ValueError("Shape differs")
    a = np.asarray(left, dtype=np.float64)
    b = np.asarray(right, dtype=np.float64)
    finite = np.isfinite(a) & np.isfinite(b)
    equal = (a == b) | (np.isnan(a) & np.isnan(b))
    return {"values": int(a.size), "unequal_values": int(np.sum(~equal)),
            "nonfinite_pattern_differences": int(np.sum(np.isfinite(a) != np.isfinite(b))),
            "max_abs_finite_difference": float(np.max(np.abs(a[finite] - b[finite]))) if finite.any() else None}


def fixed_seed_repeat(work):
    with np.errstate(all="ignore"):
        a = az.from_netcdf(work / "original-fixed-a/original.nc")
        b = az.from_netcdf(work / "original-fixed-b/original.nc")
        values = {name: numeric(a.posterior[name].values, b.posterior[name].values) for name in a.posterior}
    return {"pythonhashseed": 0, "python_numpy_tensorflow_seed": 71, "cpu_threads": 1,
            "source_arguments": {"samples": 1200, "burnin": 300, "leapfrog": 7, "fdr": 0.2},
            "reference_and_formula": "automatic; Condition * Batch", "posterior_comparison": values,
            "all_scientific_parameters_identical": not any(v["unequal_values"] for v in values.values()),
            "interpretation": "The original passes no explicit seed into TFP sample_chain; reproduce the analysis settings and compare Monte Carlo variation."}


def one_case(direct, result_dir):
    expected = json.loads((direct / "reference.json").read_text())
    run = json.loads((result_dir / "run.json").read_text())
    if run["reference_cell_type"] != expected["reference"]:
        raise ValueError("Original automatic or explicit reference selection differs")
    if not all(digest(result_dir / name) == value for name, value in run["outputs_sha256"].items()):
        raise ValueError("Packaged scientific file digest mismatch")
    src = az.from_netcdf(direct / "original.nc")
    pkg = az.from_netcdf(result_dir / "posterior.nc")
    if set(src.groups()) != set(pkg.groups()):
        raise ValueError("Lost original result groups")
    arrays = {}
    for group in src.groups():
        a, b = src[group], pkg[group]
        if set(a.data_vars) != set(b.data_vars) or a.sizes != b.sizes or set(a.coords) != set(b.coords):
            raise ValueError(f"Original result schema differs: {group}")
        if not all(np.array_equal(a.coords[name].values, b.coords[name].values) for name in a.coords):
            raise ValueError(f"Lost original axes: {group}")
        for name in a.data_vars:
            if a[name].dims != b[name].dims:
                raise ValueError(f"Lost dimensions: {group}/{name}")
            arrays[group + "/" + name] = numeric(a[name].values, b[name].values)
    # A frozen posterior removes sampling variance and tests every original summary column exactly.
    reloaded = CAResult(sampling_stats={}, model_specs={"reference": list(pkg.posterior.cell_type.values).index(
                        expected["reference"]), "formula": expected["formula"]}, **{g: pkg[g] for g in pkg.groups()})
    reloaded.set_fdr(run["fdr"])
    frozen = {}
    summary = {}
    for name, levels in [("effects", ["Covariate", "Cell Type"]), ("intercepts", ["Cell Type"])]:
        a = pd.read_csv(direct / (name+".tsv"), sep="\t", index_col=levels, float_precision="round_trip")
        b = pd.read_csv(result_dir / (name+".tsv"), sep="\t", index_col=levels, float_precision="round_trip")
        if not a.index.equals(b.index) or not a.columns.equals(b.columns):
            raise ValueError(f"Lost {name} column/row order")
        summary[name] = {**numeric(a.values, b.values), "rows": len(a), "numeric_columns": len(a.columns),
                         "byte_identical": (direct/(name+".tsv")).read_bytes() == (result_dir/(name+".tsv")).read_bytes()}
        rebuilt = reloaded.intercept_df if name == "intercepts" else reloaded.effect_df
        if [str(y) for y in rebuilt.columns] != list(b.columns):
            raise ValueError("Unexpected rescored original column names")
        frozen[name] = numeric(rebuilt.to_numpy(), b.values)
        if frozen[name]["unequal_values"]:
            raise ValueError("Original deterministic summary differs from saved packaged posterior")
        if name == "effects":
            aa, bb = a["Final Parameter"].values, b["Final Parameter"].values
            summary[name]["same_credible_decisions"] = int(np.sum((aa != 0) == (bb != 0)))
    return {"dataset_no": expected["dataset_no"], "samples": run["sample_count"], "cell_types": run["cell_type_count"],
            "packaged_inference_status": run["inference_status"],
            "direct_retained_draw_acceptance": float(src.sample_stats.is_accepted.values.mean()),
            "direct_divergences": int(src.sample_stats.diverging.values.sum()),
            "contrast_rows": run["covariate_count"], "reference": run["reference_cell_type"],
            "settings": run["sampling"], "target_fdr": run["fdr"],
            "original_inclusion_threshold": expected["threshold"], "packaged_inclusion_threshold": run["inclusion_probability_threshold"],
            "full_parameter_and_diagnostic_arrays": arrays, "original_axes_identical": True,
            "all_scientific_arrays_equal": all(v["unequal_values"] == 0 for v in arrays.values()),
            "complete_tables": summary, "frozen_original_posterior_rescoring": frozen,
            "verified_artifact_hash_count": len(run["outputs_sha256"]),
            "versions": run["versions"], "differences_from_released_stochastic_fit": expected.get("released_comparison")}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("jar", type=Path)
    p.add_argument("work", type=Path)
    p.add_argument("--packaged-root", type=Path, help="Directory with the three packaged-... result bundles")
    p.add_argument("--archive", type=Path, required=True, help="Original checksum-pinned public benchmark ZIP")
    a = p.parse_args()
    pkg = a.packaged_root or a.work
    cases = {k: one_case(a.work/("original-"+k), pkg/("packaged-"+k)/"results")
             for k in ["published", "factorial", "fixed-step"]}
    if digest(a.archive) != "e2d5967d36215770b5647386aeaabb2eca740dff47a2d63253906fe8e099e3eb":
        raise ValueError("Expected the original benchmark ZIP")
    with zipfile.ZipFile(a.archive) as z:
        released = pd.read_csv(z.open("sccoda_benchmark_data/model_comparison/sccoda_effects"),nrows=5)
    observed = pd.read_csv(pkg/"packaged-published/results/effects.tsv",sep="\t",float_precision="round_trip")
    if list(released["Cell Type"].astype(str)) != list(observed["Cell Type"].astype(str)):
        raise ValueError("Published effect rows do not match packaged cell type order")
    originals, packaged = released["Final Parameter"].values, observed["Final Parameter"].values
    cases["published"]["packaged_vs_released_stochastic_fit"] = {
            "decisions": len(packaged), "same_credible_decisions": int(np.sum((originals != 0) == (packaged != 0))),
            "same_signed_decisions": int(np.sum(np.sign(originals) == np.sign(packaged))),
            "released_nonzero": int(np.count_nonzero(originals)), "packaged_nonzero": int(np.count_nonzero(packaged)),
            "max_abs_final_parameter_difference": float(np.max(np.abs(originals-packaged)))}
    tiny = pkg/"packaged-short"
    short = json.loads((tiny/"results/run.json").read_text())
    if short["sampling"]["retained_draws"] != 1 or short["fdr"] != 1 or short["reference_absence"] != 0:
        raise ValueError("Missing single-draw endpoint control")
    warnings = (tiny/"WARNINGS.md").read_text()
    if "Fewer than four" not in warnings or "nonfinite" not in warnings:
        raise ValueError("Upstream small-chain uncertainty was not reported")
    print(json.dumps({"jar_sha256": digest(a.jar), "benchmark_archive_sha256":
          "e2d5967d36215770b5647386aeaabb2eca740dff47a2d63253906fe8e099e3eb",
          "cases": cases, "fixed_seed_original_repeat": fixed_seed_repeat(a.work),
          "short_controls": {"direct_retained_draws": [1, 2, 3],
               "direct_output_sets_present": all((a.work/("short-original-"+str(i))/"original.nc").is_file() for i in [1,2,3]),
               "packaged_retained_draws": 1, "fdr": 1, "explicit_reference_absence_threshold": 0,
               "short_draw_and_nonfinite_warnings": True,
               "original_undefined_statistics_retained": bool(pd.read_csv(tiny/"results/intercepts.tsv",sep="\t").isna().any().any())},
          "tested_source_version": "0.1.9"}, indent=2, allow_nan=False))
