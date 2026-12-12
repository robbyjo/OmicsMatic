"""Compare native grouped, intercept-only OLS on published paired slopes with original statsmodels 0.14.6."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path

import numpy as np
import statsmodels
import statsmodels.api as sm


def read_table(path):
    with path.open() as h:
        return list(csv.DictReader(h, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if statsmodels.__version__ != "0.14.6":
        raise RuntimeError(f"Use statsmodels 0.14.6, found {statsmodels.__version__}")
    args.out.mkdir()
    native = args.out / "native"
    command = ["java", "-jar", str(args.jar.resolve()), "statsmodels", "fit", "--method", "ols",
               "--input", str(args.input.resolve()), "--out", str(native.resolve()), "--response", "difference",
               "--by", "model", "--reference-version", statsmodels.__version__, "--no-config", "--no-log"]
    process = subprocess.run(command, capture_output=True, text=True)
    if process.returncode:
        raise RuntimeError(process.stdout + process.stderr)
    source = read_table(args.input)
    coefficients = read_table(native / "coefficients.tsv")
    fits = read_table(native / "fit.tsv")
    groups = sorted(set(row["model"] for row in source))
    if [len(coefficients), len(fits)] != [len(groups)] * 2:
        raise RuntimeError("Unexpected number of groups/terms")
    errors = {}
    results = []
    for group in groups:
        y = np.array([float(row["difference"]) for row in source if row["model"] == group])
        model = sm.OLS(y, np.ones((len(y), 1)), hasconst=True).fit()
        ci = model.conf_int()[0]
        reference_coef = dict(estimate=model.params[0], std_error=model.bse[0], statistic=model.tvalues[0],
                              pvalue=model.pvalues[0], ci_low=ci[0], ci_high=ci[1])
        reference_fit = dict(nobs=model.nobs, rank=model.model.rank, df_model=model.df_model,
                             df_resid=model.df_resid, scale=model.scale, ssr=model.ssr, r_squared=model.rsquared)
        for rows, reference in ((coefficients, reference_coef), (fits, reference_fit)):
            selected = [r for r in rows if r["model"] == group]
            if len(selected) != 1:
                raise RuntimeError(f"Expected one row for {group}")
            for field, expected in reference.items():
                observed = float(selected[0][field])
                delta = abs(expected - observed)
                tolerance = 1e-9 if field in ("ci_low", "ci_high") else 1e-10
                if not math.isclose(expected, observed, abs_tol=tolerance, rel_tol=1e-10):
                    raise ValueError(f"{group} {field}: native={observed}, reference={expected}")
                errors[field] = max(errors.get(field, 0), delta)
        results.append({"model": group, "matched_published_gene_pairs": int(model.nobs),
                        "original": {**reference_coef, **reference_fit}})
    receipt = {"source": "P194 Table S8, complete sex-paired single-gene estimates", "method": "unweighted OLS",
               "response": "published male slope minus published female slope", "design": "intercept only by trait and disease status",
               "scope": "secondary descriptive regression", "statsmodels": statsmodels.__version__,
               "jar_sha256": hashlib.sha256(args.jar.read_bytes()).hexdigest(),
               "input_sha256": hashlib.sha256(args.input.read_bytes()).hexdigest(), "models": results,
               "checked_values": len(results) * (len(reference_coef) + len(reference_fit)),
               "max_abs_error_by_field": errors, "abs_tolerance": 1e-10, "ci_abs_tolerance": 1e-9, "relative_tolerance": 1e-10}
    report = json.dumps(receipt, sort_keys=True, indent=2, default=float)
    (args.out / "secondary-comparison.json").write_text(report + "\n")
    print(report)


if __name__ == "__main__":
    main()
