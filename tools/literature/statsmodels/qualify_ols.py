"""Compare the packaged native OLS command to NIST StRD and the installed statsmodels release."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile

import numpy as np
import statsmodels
import statsmodels.api as sm


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def packaged(jar, folder, name, design, response, intercept):
    data = folder / (name + ".tsv")
    terms = ["x" + str(i + 1) for i in range(design.shape[1])]
    with data.open("w", newline="") as stream:
        table = csv.writer(stream, delimiter="\t")
        table.writerow(["y"] + terms)
        table.writerows([y, *x] for y, x in zip(response, design))
    target = folder / name
    cmd = ["java", "-jar", str(jar), "statsmodels", "fit", "--method", "ols",
           "--input", str(data), "--response", "y", "--intercept", str(intercept).lower(),
           "--out", str(target), "--no-config", "--no-log"]
    if terms:
        cmd += ["--predictors", ",".join(terms)]
    run = subprocess.run(cmd, capture_output=True, text=True)
    if run.returncode:
        raise ValueError(name + " native OLS failed: " + run.stderr[-1000:])
    return rows(target / "coefficients.tsv"), rows(target / "fit.tsv")[0]


def original(design, response, intercept):
    x = np.column_stack([np.ones(len(response)), design]) if intercept else design
    with np.errstate(divide="ignore", invalid="ignore"):
        out = sm.OLS(response, x).fit()
        return out, np.column_stack([out.params, out.bse, out.tvalues, out.pvalues, out.conf_int()])


def finite_check(actual, expected, tol, label):
    if math.isnan(expected):
        assert math.isnan(actual), (label, actual, expected)
        return 0.
    if math.isinf(expected):
        assert actual == expected, (label, actual, expected)
        return 0.
    error = abs(actual - expected) / max(abs(expected), 1e-14)
    assert error <= tol or abs(actual - expected) < 1e-14, (label, actual, expected, error)
    return error


def benchmark(jar, folder, ref):
    lines = ref.read_text(encoding="ascii").splitlines()
    terms = [list(map(float, line.split()[1:])) for line in lines if re.match(r"^\s*B\d+\s", line)]
    residual, = [line.split() for line in lines if re.match(r"^Residual\s+\d", line)]
    r2, = [float(line.split()[-1]) for line in lines if line.lstrip().startswith("R-Squared")]
    start, = [i for i, line in enumerate(lines) if re.match(r"^Data:\s+y\s+x", line)]
    raw = np.array([list(map(float, line.split())) for line in lines[start+1:] if line.strip()])
    design, y = raw[:, 1:], raw[:, 0]
    intercept = ref.stem != "NoInt1"
    coefficients, fit = packaged(jar, folder, ref.stem, design, y, intercept)
    out, original_values = original(design, y, intercept)
    assert len(terms) == len(coefficients) == len(original_values)
    tol = 1e-7 if ref.stem == "Longley" else 1e-10
    nist_errors, direct_errors = [], []
    for i, row in enumerate(coefficients):
        for j, key in enumerate(["estimate", "std_error", "statistic", "pvalue", "ci_low", "ci_high"]):
            value = float(row[key])
            if j < 2:
                nist_errors.append(finite_check(value, terms[i][j], tol, (ref.stem, i, key)))
            direct_errors.append(finite_check(value, original_values[i,j], tol, (ref.stem, i, key)))
    for key, certified in [("ssr", residual[2]), ("scale", residual[3]), ("r_squared", r2), ("df_resid", residual[1])]:
        nist_errors.append(finite_check(float(fit[key]), float(certified), tol, (ref.stem, key)))
    assert int(fit["nobs"]) == len(y) and int(fit["rank"]) == int(out.model.rank)
    return dict(dataset=ref.stem, observations=len(y), parameters=len(terms), intercept=intercept,
                nist_fields=len(nist_errors), original_coefficient_fields=len(direct_errors),
                max_nist_relative_difference=max(nist_errors), max_original_relative_difference=max(direct_errors),
                relative_tolerance=tol, sha256=hashlib.sha256(ref.read_bytes()).hexdigest())


def special(jar, folder):
    cases = [
        ("implicit-constant", [[1,0],[0,1],[1,0],[0,1],[1,0]], [1,5,3,3,7]),
        ("duplicate-column", [[1,1],[2,2],[3,3],[4,4]], [2,5,4,9]),
        ("zero-column", [[0],[0],[0]], [1,2,4]),
        ("distinct-rank-cutoffs", [[1,0],[0,8e-16],[0,0],[0,0]], [2,3,4,5]),
        ("wide-design", [[1,0,0],[0,1,0]], [2,3]),
        ("intercept-only", [[],[],[],[]], [1,4,2,8]),
    ]
    records = []
    for name, x, y in cases:
        x, y = np.array(x), np.array(y)
        intercept = name == "intercept-only"
        coefficients, fit = packaged(jar, folder, name, x, y, intercept)
        out, fields = original(x, y, intercept)
        assert int(fit["rank"]) == out.model.rank and float(fit["df_model"]) == out.df_model
        assert float(fit["df_resid"]) == out.df_resid
        for i, row in enumerate(coefficients):
            for j,key in enumerate(["estimate","std_error","statistic","pvalue","ci_low","ci_high"]):
                finite_check(float(row[key]), fields[i,j], 1e-10, (name, i, key))
        records.append(dict(design=name, observations=len(y), rank=int(out.model.rank),
                            df_model=int(out.df_model), df_resid=int(out.df_resid), coefficient_fields=6*len(fields)))
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jar", type=Path)
    parser.add_argument("reference_dir", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        result = [benchmark(args.jar, Path(tmp), args.reference_dir / (n+".dat")) for n in ["Longley","Norris","NoInt1"]]
        limits = special(args.jar, Path(tmp))
    proof = dict(status="PASS", statsmodels=statsmodels.__version__, jar_sha256=hashlib.sha256(args.jar.read_bytes()).hexdigest(),
                 certified=result, design_controls=limits)
    args.output.write_text(json.dumps(proof, indent=2)+"\n", encoding="utf8")
