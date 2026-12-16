"""Compare glmnet fit and fit-original with direct cv.glmnet on full coefficient and prediction tables."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
import os
from pathlib import Path
import statistics
import subprocess
import sys

from glmnet_stability import deviation, keys, require, rows, runtime


def read(p):
    path = rows(p / "path.tsv")
    grid = [float(r["lambda"]) for r in path]
    index = {v: i for i, v in enumerate(grid)}
    require(grid and len(grid) == len(index) and all(0 < v < math.inf for v in grid), "Invalid lambda path")
    require(grid == sorted(grid, reverse=True), "Unordered lambda path")

    def table(name, identity, field):
        result = keys(rows(p / (name + ".tsv")), lambda r: (index[float(r["lambda"])], *identity(r)))
        return {k: float(r[field]) for k, r in result.items()}

    selection = keys(rows(p / "selection.tsv"), lambda r: r["rule"])
    require(set(selection) == {"lambda.min", "lambda.1se"}, "Missing selection rule")
    return dict(grid=grid, cvm={i: float(r["cvm"]) for i, r in enumerate(path)},
                cvsd={i: float(r["cvsd"]) for i, r in enumerate(path)},
                nzero=[int(r["nzero"]) for r in path],
                selection={k: index[float(v["lambda"])] for k, v in selection.items()},
                coefficient=table("coefficients", lambda r: (r["term"],), "coefficient"),
                prediction=table("predictions", lambda r: (r["sample_id"], int(r["fold"])), "prediction"))


def compare(ref, obs, direct):
    require(len(ref["grid"]) == len(obs["grid"]) and
            all(math.isclose(x, y, rel_tol=2e-12) for x, y in zip(ref["grid"], obs["grid"])),
            "The compared regularization paths differ")
    delta = {k: deviation(ref[k], obs[k]) for k in ("coefficient", "prediction", "cvm", "cvsd")}
    support = sum(a != b for a, b in zip(ref["nzero"], obs["nzero"]))
    selected = ref["selection"] == obs["selection"]
    if direct:
        require(max(delta.values()) <= 1e-10 and support == 0 and selected,
                "An upstream replay failed the 1e-10, support or selection check")
    return dict(points=len(ref["grid"]), coefficients=len(ref["coefficient"]),
                predictions=len(ref["prediction"]), nonzero_count_mismatches=support,
                both_rules_equal=selected, max_abs=delta)


def aggregate(cases):
    result = {k: sum(c[k] for c in cases)
              for k in ("points", "coefficients", "predictions", "nonzero_count_mismatches")}
    result["models"] = len(cases)
    result["both_rules_equal"] = sum(c["both_rules_equal"] for c in cases)
    result["max_abs"] = {k: max(c["max_abs"][k] for c in cases) for k in cases[0]["max_abs"]}
    return result


def paper(models, fits):
    design = json.loads((models / "design.json").read_text())
    published = keys(rows(models / "published.tsv"), lambda r: (r["region"], r["term"]))
    require(len(published) == 255 and len(fits) == 17, "Incomplete R020 coefficient table")
    result = {}
    for rule in ("lambda.min", "lambda.1se"):
        actual, estimated = [], []
        for (region, term), row in published.items():
            model = fits[Path(design["region_to_input"][region]).stem]
            actual.append(float(row["coefficient"]))
            estimated.append(model["coefficient"][model["selection"][rule], term])

        def sign(x):
            return int(x > 0) - int(x < 0)

        counts = Counter(zip(map(sign, actual), map(sign, estimated)))
        result[rule] = dict(n=len(published), pearson=statistics.correlation(actual, estimated),
                            zero_both=counts[0, 0], same_sign_nonzero=counts[1, 1]+counts[-1, -1],
                            opposite_sign=counts[-1, 1]+counts[1, -1],
                            new_nonzero=counts[0, 1]+counts[0, -1],
                            lost_nonzero=counts[1, 0]+counts[-1, 0])
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jar", type=Path)
    parser.add_argument("out", type=Path, help="A new private result directory")
    parser.add_argument("--sha256", required=True)
    parser.add_argument("--controls", type=Path, help="Directory from glmnet_controls.R")
    parser.add_argument("--atlas", type=Path, help="Directory containing models, stock and stock-tight")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--workers", type=int, default=2)
    a = parser.parse_args()
    if not (a.controls or a.atlas):
        parser.error("Specify --controls, --atlas, or both.")
    with a.jar.open("rb") as stream:
        require(hashlib.file_digest(stream, "sha256").hexdigest() == a.sha256, "JAR checksum mismatch")
    a.out.mkdir(mode=0o700)

    jobs = {}
    if a.controls:
        for name, alpha, family in (("R017-binomial", .5, "binomial"), ("R017-gaussian", .5, "gaussian"),
                                    ("P170-control", 1, "binomial"), ("P076-control", 0, "gaussian"),
                                    ("R015-control", .5, "gaussian"), ("R040-base-control", .5, "gaussian"),
                                    ("R040-extra-control", .5, "gaussian")):
            base = a.controls / name
            jobs[name] = (base / "data.tsv", alpha, family, base / "auto", base / "fixed", base / "tight")
    atlas = set()
    if a.atlas:
        design = json.loads((a.atlas / "models/design.json").read_text())
        for fname in design["region_to_input"].values():
            require(fname == Path(fname).name and fname.endswith(".tsv"), "Invalid R020 model name")
            name = Path(fname).stem
            require(name not in jobs, "Duplicate model name")
            data = a.atlas / "models" / fname
            require(hashlib.sha256(data.read_bytes()).hexdigest() == design["input_sha256"][fname],
                    "Rebuild the R020 models. A matrix digest differs.")
            jobs[name] = (data, 1, "gaussian", a.atlas / "stock" / (name + "-auto"),
                          a.atlas / "stock" / (name + "-fixed"), a.atlas / "stock-tight" / (name + "-fixed"))
            atlas.add(name)

    def run(name):
        data, alpha, family, auto, fixed, tight = jobs[name]

        def fit(operation, grid):
            out = a.out / (name + "-" + operation + "-" + grid)
            cmd = ["java", "-Xmx1g", "-jar", str(a.jar.resolve()), "glmnet", operation,
                   "--data", str(data), "--out", str(out), "--family", family, "--alpha", str(alpha),
                   "--lambdas", "auto" if grid == "auto" else "0.3,0.1,0.03,0.01",
                   "--no-config", "--no-log"]
            if operation == "fit-original":
                cmd.extend(["--rscript", a.rscript])
            env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
            subprocess.run(cmd, check=True, env=env, stdout=sys.stderr)
            if operation == "fit-original":
                runtime(out)
            return read(out)

        upstream = fit("fit-original", "auto")
        native = fit("fit", "fixed")
        stock = read(fixed)
        summary = dict(automatic=compare(read(auto), upstream, True),
                       fixed=compare(stock, fit("fit-original", "fixed"), True),
                       native=compare(stock, native, False), native_vs_tight=compare(read(tight), native, False))
        return summary, upstream

    with ThreadPoolExecutor(max_workers=a.workers) as pool:
        fits = dict(zip(jobs, pool.map(run, jobs)))
    result = dict(jar_sha256=a.sha256, glmnet="4.1-8")
    result["controls"] = {k: v[0] for k, v in fits.items() if k not in atlas}
    if atlas:
        result["R020"] = {op: aggregate([fits[name][0][op] for name in atlas])
                          for op in ("automatic", "fixed", "native", "native_vs_tight")}
        result["R020_published"] = paper(a.atlas / "models", {k: fits[k][1] for k in atlas})
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    try:
        main()
    except subprocess.CalledProcessError as exc:
        sys.exit(exc.returncode)
