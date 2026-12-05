"""Run original CPU scCODA 0.1.9 HMC for a sample-by-cell-type count matrix."""
import argparse
import csv
import hashlib
import json
import os
import random
import re
import sys
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "TF_NUM_INTRAOP_THREADS", "TF_NUM_INTEROP_THREADS"):
    os.environ[name] = "1"
os.environ.update(CUDA_VISIBLE_DEVICES="-1", TF_ENABLE_ONEDNN_OPTS="0", TF_CPP_MIN_LOG_LEVEL="2")

REQUIRED = {"scCODA": "0.1.9", "tensorflow-cpu": "2.12.1", "tensorflow-probability": "0.20.1",
            "numpy": "1.23.5", "pandas": "1.5.3", "scipy": "1.10.1", "arviz": "0.12.1",
            "anndata": "0.8.0", "patsy": "0.5.6", "xarray": "2023.1.0"}
NAME = re.compile(r"[A-Za-z][A-Za-z0-9_]*")


def runtime():
    for pkg, expected in REQUIRED.items():
        if version(pkg) != expected:
            raise ImportError(f"Expected {pkg} {expected}; found {version(pkg)}")
    import anndata
    import arviz
    import numpy
    import pandas
    import patsy
    import tensorflow
    from sccoda.util.comp_ana import CompositionalAnalysis
    return anndata, arviz, numpy, pandas, patsy, tensorflow, CompositionalAnalysis


def table(path, pd):
    with path.open(encoding="utf-8", newline="") as f:
        r = csv.reader(f, delimiter="\t", strict=True)
        header = next(r, [])
        if len(header) < 2 or header[0] != "sample_id" or any(not x.strip() for x in header) or len(header) != len(set(header)):
            raise ValueError(f"Expected sample_id followed by unique nonempty column names in {path}")
        rows = []
        seen = set()
        for line, row in enumerate(r, start=2):
            if len(row) != len(header) or any(not x.strip() for x in row) or row[0] in seen:
                raise ValueError(f"Missing value, duplicate sample or wrong field count at {path}:{line}")
            seen.add(row[0])
            rows.append(row)
    if not rows:
        raise ValueError(f"No samples in {path}")
    return pd.DataFrame(rows, columns=header).set_index("sample_id")


def design(covariates, formula, baselines, pd, np, patsy):
    # Parsing creates factor objects without evaluating Python. Only bare metadata fields can proceed to dmatrix.
    desc = patsy.ModelDesc.from_formula(formula)
    if desc.lhs_termlist or not any(not term.factors for term in desc.rhs_termlist):
        raise ValueError("Use a right-hand-side formula with an intercept.")
    factors = {factor.name() for term in desc.rhs_termlist for factor in term.factors}
    if not factors or any(not NAME.fullmatch(k) or k not in covariates.columns for k in factors):
        raise ValueError("Formula factors must be known bare covariate names; use +, *, or : for terms.")
    declared = {}
    for entry in baselines:
        field, sep, level = entry.partition("=")
        if not sep or field not in factors or level not in set(covariates[field]) or field in declared:
            raise ValueError(f"Invalid or duplicated --baseline {entry}; use a model field and observed category.")
        declared[field] = level
    typed = covariates.copy()
    for col in covariates:
        if col in declared:
            levels = [declared[col]] + sorted(set(covariates[col]) - {declared[col]})
            typed[col] = pd.Categorical(covariates[col], categories=levels)
        else:
            try:
                numeric = pd.to_numeric(covariates[col], errors="raise")
            except ValueError:
                continue
            if not np.isfinite(numeric).all():
                raise ValueError(f"Nonfinite numeric metadata: {col}")
            typed[col] = numeric
    matrix = patsy.dmatrix(desc, typed, NA_action="raise")
    if matrix.shape[0] != len(covariates) or matrix.shape[1] <= 1 or matrix.design_info.column_names[0] != "Intercept":
        raise ValueError("Model requires a complete design with an intercept and at least one effect.")
    return typed, matrix


def write_frame(frame, path):
    frame.to_csv(path, sep="\t", float_format="%.17g", na_rep="NaN", lineterminator="\n")


def sha(path):
    checksum = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def inference_diagnostics(accepted, divergences, retained):
    if accepted == 0 or divergences == retained:
        return "unreportable", (f"UNREPORTABLE FIT. HMC accepted {accepted} of {retained} retained draws; "
                f"{divergences} were divergent. This chain cannot support inference. Original outputs are retained. "
                "Inspect the trace and rerun with a suitable step size and adaptation, then compare independent chains.")
    return "requires-convergence-review", None


def fit(args, libs):
    ad, az, np, pd, patsy, tf, analysis = libs
    if not (0 <= args.seed < 2**31 and args.draws > args.burnin >= 0
            and args.leapfrog >= 1 and np.isfinite(args.step_size) and args.step_size > 0
            and 0 <= args.fdr <= 1 and 0 <= args.reference_absence <= 1
            and (args.adapt_steps is None or args.adapt_steps >= 0)):
        raise ValueError("Check sampler ranges, positive step size, FDR and reference absence; leave at least one retained draw.")
    counts = table(args.counts, pd)
    cov = table(args.covariates, pd)
    if len(counts.columns) < 2 or len(counts.index) < 2 or set(counts.index) != set(cov.index):
        raise ValueError("Supply the same sample IDs in both inputs, at least two samples and two cell types.")
    if not all(re.fullmatch(r"[0-9]+", x) and int(x) <= 2**53 for col in counts for x in counts[col]):
        raise ValueError("Supply finite nonnegative whole counts representable exactly as float64.")
    y = counts.to_numpy(dtype=np.float64)
    if (y.sum(axis=1) <= 0).any():
        raise ValueError("Every sample needs a positive total count.")
    requested_reference = args.reference
    if requested_reference != "automatic" and requested_reference not in counts.columns:
        if not re.fullmatch(r"[0-9]+", requested_reference) or int(requested_reference) >= len(counts.columns):
            raise ValueError("--reference must be automatic, an exact cell-type name, or a valid zero-based column.")
        requested_reference = int(requested_reference)
    metadata, matrix = design(cov.loc[counts.index], args.formula, args.baseline, pd, np, patsy)
    warnings = ["The original HMC returns one chain. Between-chain convergence (R-hat) is unavailable. "
                "Independent original runs can produce different draws and effect estimates with the same seed. "
                "Compare independent runs and inspect posterior diagnostics before interpreting effects."]
    if args.draws - args.burnin < 4:
        warnings.append("Fewer than four posterior draws remain. Original intervals and standard deviations may be "
                        "unstable or undefined. Increase --draws before interpreting effects.")
    if np.linalg.matrix_rank(matrix) < matrix.shape[1]:
        warnings.append("The design is rank-deficient. Inspect the covariates and contrasts before interpreting effects.")
    zeros = int((y == 0).sum())
    if zeros:
        warnings.append(f"The original model replaced {zeros} zero count entries with 0.5 after reference selection.")
    data = ad.AnnData(X=y, obs=metadata, var=pd.DataFrame(index=counts.columns), dtype=np.float64)
    random.seed(args.seed)
    np.random.seed(args.seed)
    tf.random.set_seed(args.seed)
    model = analysis(data, formula=args.formula, reference_cell_type=requested_reference,
                     automatic_reference_absence_threshold=args.reference_absence)
    settings = dict(num_results=args.draws, num_burnin=args.burnin, num_leapfrog_steps=args.leapfrog,
                    step_size=args.step_size, verbose=False)
    if args.adapt_steps is not None:
        settings["num_adapt_steps"] = args.adapt_steps
    result = model.sample_hmc(**settings)
    result.set_fdr(est_fdr=args.fdr)
    posterior = result.posterior
    draw_count = int(posterior.sizes["draw"])
    if draw_count != args.draws-args.burnin or posterior.sizes["chain"] != 1:
        raise RuntimeError("Unexpected original chain dimensions; inspect the pinned environment.")
    if any(not np.isfinite(v.values).all() for v in posterior.data_vars.values()):
        raise ValueError("Nonfinite posterior parameter. Inspect input counts/design and sampler settings before retrying.")
    if not np.isfinite(result.effect_df.to_numpy(dtype=float)).all() or not np.isfinite(result.intercept_df.to_numpy(dtype=float)).all():
        warnings.append("Original summary tables contain nonfinite values. Inspect posterior samples and effective coverage.")
    stats = result.sample_stats
    acceptance = float(np.mean(stats["is_accepted"].values))
    divergences = int(np.sum(stats["diverging"].values))
    inference_status, diagnostic = inference_diagnostics(int(np.sum(stats["is_accepted"].values)), divergences, draw_count)
    if diagnostic:
        warnings.insert(0, diagnostic)
    if divergences or not 0.5 <= acceptance <= 0.99:
        warnings.append(f"HMC had {divergences} divergences and acceptance {acceptance:.6g}. Inspect step size and adaptation.")
    # Source API may run worker-created staging paths; never overwrite a previous successful bundle.
    if args.out.exists() and any(args.out.iterdir()):
        raise ValueError("Choose an empty output directory.")
    args.out.mkdir(exist_ok=True)
    write_frame(result.effect_df, args.out / "effects.tsv")
    write_frame(result.intercept_df, args.out / "intercepts.tsv")
    betas = posterior["beta"].values[0]
    y_bar = float(np.mean(np.sum(result.observed_data["y"].values, axis=1)))
    with (args.out / "effect-statistics.tsv").open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["covariate", "cell_type", "intercept", "inclusion_probability", "mean_nonzero", "mean_sample_total"])
        for i, covariate in enumerate(posterior.coords["covariate"].values):
            for j, cell in enumerate(posterior.coords["cell_type"].values):
                draws = betas[:, i, j]
                selected = draws[np.abs(draws) > 1e-3]
                values = (result.intercept_df.loc[cell, "Final Parameter"], len(selected)/len(draws),
                          np.mean(selected) if len(selected) else 0, y_bar)
                writer.writerow([covariate, cell] + [format(v, ".17g") for v in values])
    # Serialize all original grouped arrays with named axes, even when the same label occurs in two terms.
    # Legacy ArviZ compresses string coordinate variables when compress=True.
    # netCDF4 cannot apply that filter to variable-length strings.
    result.to_netcdf(str(args.out / "posterior.nc"), compress=False)
    outputs = {name: sha(args.out / name) for name in ("effects.tsv", "intercepts.tsv", "effect-statistics.tsv", "posterior.nc")}
    info = {"schema_version": 1, "status": "completed-with-warnings" if warnings else "completed",
            "warnings": warnings, "inference_status": inference_status, "versions": {p: version(p) for p in REQUIRED},
            "sample_count": len(counts), "cell_type_count": len(counts.columns),
            "covariate_count": len(model.covariate_names), "covariate_names": list(model.covariate_names),
            "formula": args.formula, "baseline": args.baseline, "reference_cell_type": str(counts.columns[model.reference_cell_type]),
            "reference_request": args.reference, "reference_absence": args.reference_absence,
            "fdr": args.fdr, "inclusion_probability_threshold": float(result.model_specs["threshold_prob"]),
            "zero_counts_replaced": zeros,
            "sampling": {"chains": 1, "num_results": args.draws, "num_burnin": args.burnin, "retained_draws": draw_count,
                         "num_leapfrog_steps": args.leapfrog, "step_size": args.step_size, "seed": args.seed,
                         "num_adapt_steps": int(.8 * args.burnin) if args.adapt_steps is None else args.adapt_steps,
                         "acceptance_rate": acceptance, "divergences": divergences, "rhat": None},
            "outputs_sha256": outputs}
    (args.out / "run.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for opt in ("counts", "covariates", "out"):
        p.add_argument("--" + opt, required=True, type=Path)
    p.add_argument("--formula", required=True)
    p.add_argument("--reference", default="automatic")
    p.add_argument("--baseline", action="append", default=[])
    p.add_argument("--seed", default=1, type=int)
    p.add_argument("--draws", default=20000, type=int)
    p.add_argument("--burnin", default=5000, type=int)
    p.add_argument("--adapt-steps", type=int)
    p.add_argument("--leapfrog", default=10, type=int)
    p.add_argument("--step-size", default=.01, type=float)
    p.add_argument("--fdr", default=.05, type=float)
    p.add_argument("--reference-absence", default=.05, type=float)
    args = p.parse_args()
    try:
        libs = runtime()
    except (ImportError, PackageNotFoundError, OSError) as exc:
        print(f"SKIP3. Restore the pinned scCODA 0.1.9 CPU environment using install_cpu.sh. {exc}", file=sys.stderr)
        return 3
    try:
        fit(args, libs)
    except Exception as exc:
        print(f"FAIL2. {type(exc).__name__}: {exc}. Inspect counts, design, reference and sampling settings, then retry.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
